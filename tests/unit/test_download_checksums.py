"""Unit tests for the downloader's checksum verification.

Pinning a dataset to an immutable release URL only buys reproducibility if the
bytes are actually checked, so this covers the verification path rather than the
(network-bound) download itself.
"""

import hashlib
import importlib.util
from pathlib import Path

import pytest

DOWNLOADER_PATH = Path(__file__).resolve().parents[2] / "scripts" / "download_data.py"


@pytest.fixture(scope="module")
def downloader():
    """Import the CLI script as a module so its helpers can be exercised."""
    spec = importlib.util.spec_from_file_location("download_data", DOWNLOADER_PATH)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture
def payload(tmp_path):
    path = tmp_path / "doid.obo"
    path.write_bytes(b"format-version: 1.2\n")
    return path


class TestVerifyChecksum:
    def test_matching_digest_passes(self, downloader, payload):
        digest = hashlib.sha256(payload.read_bytes()).hexdigest()
        downloader.verify_checksum(payload, ("sha256", digest))  # does not raise

    def test_mismatch_names_both_digests(self, downloader, payload):
        with pytest.raises(downloader.ChecksumError, match="sha256 mismatch"):
            downloader.verify_checksum(payload, ("sha256", "00" * 32))

    def test_streams_in_chunks(self, downloader, tmp_path):
        # Larger than one read block, so the incremental update path is used.
        path = tmp_path / "big.bin"
        blob = b"x" * (downloader.CHUNK_SIZE * 2 + 7)
        path.write_bytes(blob)
        assert (
            downloader.file_digest(path, "sha256") == hashlib.sha256(blob).hexdigest()
        )

    def test_other_algorithms_supported(self, downloader, payload):
        digest = hashlib.md5(payload.read_bytes()).hexdigest()
        downloader.verify_checksum(payload, ("md5", digest))


class TestInterpro85Group:
    """The archived t0 InterPro release is opt-in, pinned, and lands where the
    temporal benchmark's runbook reads it."""

    def test_members_are_pinned_to_the_85_0_release(self, downloader):
        from config.settings import config

        for name in downloader.DATASET_GROUPS["interpro-85"]:
            source = config.data_sources[name]
            assert source.url.startswith(
                "https://ftp.ebi.ac.uk/pub/databases/interpro/releases/85.0/"
            )
            assert source.subdir == "interpro_archive/85.0"
            assert source.checksum_parts() is not None
            assert source.size_bytes is not None
            assert not source.required
            assert name not in downloader.DEFAULT_DATASETS

    def test_protein2ipr_is_checked_against_the_published_md5(self, downloader):
        from config.settings import config

        source = config.data_sources["interpro_85_protein2ipr"]
        # The content of releases/85.0/protein2ipr.dat.gz.md5.
        assert source.checksum_parts() == ("md5", "ad41fd5c4a8dc83303683a19a34ec0f1")

    def test_files_keep_their_release_names(self, downloader):
        from config.settings import config

        names = {
            downloader._filename_for(config.data_sources[name].url, name)
            for name in downloader.DATASET_GROUPS["interpro-85"]
        }
        assert names == {"protein2ipr.dat.gz", "interpro2go", "entry.list"}


class _FakeResponse:
    """Stand-in for a streamed ``requests`` response carrying ``body``."""

    def __init__(self, body: bytes):
        self.body = body
        self.headers = {"Content-Length": str(len(body))}

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False

    def raise_for_status(self):
        pass

    def iter_content(self, chunk_size):
        yield self.body


class TestDownloadOneVerifiesBeforePlacing:
    """A pinned file that fails its check never stays at the path later steps
    read: a new download is checked before the rename, and a file already
    present is moved aside so the next run fetches it again."""

    BODY = b"protein2ipr bytes\n"

    @pytest.fixture
    def fetch(self, downloader, monkeypatch):
        def fake_get(url, stream, timeout):
            return _FakeResponse(self.BODY)

        monkeypatch.setattr(downloader.requests, "get", fake_get)

    def test_good_download_is_placed(self, downloader, fetch, tmp_path):
        dest = tmp_path / "protein2ipr.dat.gz"
        digest = hashlib.md5(self.BODY).hexdigest()
        assert downloader.download_one(
            "https://example.invalid/x",
            dest,
            force=False,
            timeout=1,
            size_bytes=len(self.BODY),
            checksum=("md5", digest),
        )
        assert dest.read_bytes() == self.BODY
        assert not dest.with_suffix(".gz.part").exists()

    def test_bad_checksum_leaves_nothing_at_dest(self, downloader, fetch, tmp_path):
        dest = tmp_path / "protein2ipr.dat.gz"
        with pytest.raises(downloader.ChecksumError):
            downloader.download_one(
                "https://example.invalid/x",
                dest,
                force=False,
                timeout=1,
                checksum=("md5", "00" * 16),
            )
        assert not dest.exists()
        assert not dest.with_suffix(".gz.part").exists()

    def test_bad_size_leaves_nothing_at_dest(self, downloader, fetch, tmp_path):
        dest = tmp_path / "protein2ipr.dat.gz"
        with pytest.raises(downloader.ChecksumError):
            downloader.download_one(
                "https://example.invalid/x",
                dest,
                force=False,
                timeout=1,
                size_bytes=len(self.BODY) + 1,
            )
        assert not dest.exists()
        assert not dest.with_suffix(".gz.part").exists()

    def test_bad_existing_file_is_moved_aside(self, downloader, tmp_path):
        dest = tmp_path / "protein2ipr.dat.gz"
        dest.write_bytes(b"truncated")
        with pytest.raises(downloader.ChecksumError):
            downloader.download_one(
                "https://example.invalid/x",
                dest,
                force=False,
                timeout=1,
                checksum=("md5", "00" * 16),
            )
        assert not dest.exists()
        assert dest.with_suffix(".gz.bad").read_bytes() == b"truncated"

    def test_good_existing_file_is_kept(self, downloader, tmp_path):
        dest = tmp_path / "protein2ipr.dat.gz"
        dest.write_bytes(self.BODY)
        digest = hashlib.md5(self.BODY).hexdigest()
        assert not downloader.download_one(
            "https://example.invalid/x",
            dest,
            force=False,
            timeout=1,
            checksum=("md5", digest),
        )
        assert dest.read_bytes() == self.BODY
