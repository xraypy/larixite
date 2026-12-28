"""Tests for the download of the AMCSD database (no network access)."""

from pathlib import Path
from types import SimpleNamespace

import pytest

from larixite import amcsd

GOOD: bytes = Path(amcsd.__file__).with_name(amcsd.AMCSD_TRIM).read_bytes()
BAD: bytes = b"<html>temporarily unavailable</html>"


@pytest.fixture
def dbfull(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> Path:
    """Path of the full database in an empty user folder"""
    folder = tmp_path / "user"
    folder.mkdir()
    # copy of the trimmed database: opening it modifies the file
    trimmed = tmp_path / amcsd.AMCSD_TRIM
    trimmed.write_bytes(GOOD)
    monkeypatch.setattr(amcsd, "AMCSD_TRIM", trimmed.as_posix())
    monkeypatch.setattr(amcsd, "user_folder", folder.as_posix())
    monkeypatch.setattr(amcsd, "_CIFDB", None)
    return folder / amcsd.AMCSD_FULL


def serve(monkeypatch: pytest.MonkeyPatch, *contents: bytes) -> list[str]:
    """Answer 200 with the given contents, then fail; return the requested URLs"""
    urls: list[str] = []

    def get(url: str, **kws: object) -> SimpleNamespace:
        urls.append(url)
        if len(urls) > len(contents):
            raise OSError("no network")
        return SimpleNamespace(status_code=200, content=contents[len(urls) - 1])

    monkeypatch.setattr(amcsd.requests, "get", get)
    return urls


def test_bad_download_tries_next_source(
    dbfull: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    urls = serve(monkeypatch, BAD, GOOD)
    assert amcsd.get_amcsd() is amcsd._CIFDB
    assert len(urls) == 2
    assert dbfull.read_bytes()[:15] == b"SQLite format 3"
    assert [p.name for p in dbfull.parent.iterdir()] == [dbfull.name]


def test_all_bad_downloads_fall_back(
    dbfull: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    urls = serve(monkeypatch, BAD, BAD, BAD)
    assert isinstance(amcsd.get_amcsd(), amcsd.AMCSD)
    assert len(urls) == len(amcsd.SOURCE_URLS)
    assert list(dbfull.parent.iterdir()) == []


def test_invalid_stored_file_is_replaced(
    dbfull: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dbfull.write_bytes(BAD)
    serve(monkeypatch, GOOD)
    amcsd.get_amcsd()
    assert amcsd.isAMCSD(dbfull)
    assert dbfull.with_name(f"{dbfull.name}.invalid").read_bytes() == BAD


def test_invalid_stored_file_without_network(
    dbfull: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dbfull.write_bytes(BAD)
    serve(monkeypatch)
    assert isinstance(amcsd.get_amcsd(), amcsd.AMCSD)
    assert dbfull.read_bytes() == BAD


def test_valid_stored_file_is_not_downloaded(
    dbfull: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    dbfull.write_bytes(GOOD)
    urls = serve(monkeypatch, BAD)
    amcsd.get_amcsd()
    assert urls == []
