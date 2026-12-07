"""Tests for the raw-observation archive wrapper."""

from __future__ import annotations

import pytest
from astropy.table import Table

from starsearch.rawArchive import RawArchive


def test_constructor_search_and_dates(fake_eso) -> None:
    archive = RawArchive("observer", eso=fake_eso)
    assert fake_eso.logins == [("observer", False)]
    assert list(archive.search("star", "harps", 58000)["Dataset ID"]) == ["raw-b"]
    assert len(archive.search("star", date="2020-01-01")) == 2
    assert list(archive.search_release_date("star"))[-1] == "2024-01-01"
    assert list(archive.search_observation_date("star")) == [57000, 59000, 60000]
    with pytest.raises(ValueError, match="must not be empty"):
        archive.search("")


def test_string_time_column(fake_eso) -> None:
    def query_main(column_filters=None, cache=True):
        del column_filters, cache
        return Table(
            {
                "Dataset ID": ["a", "b"],
                "instrument_name": ["HARPS", "UVES"],
                "exp_start": ["2019-01-01", "2022-01-01"],
                "release_date": ["2020-01-01", "2023-01-01"],
            }
        )

    fake_eso.query_main = query_main
    archive = RawArchive(eso=fake_eso)
    assert len(archive.search("star", date="2020-01-01")) == 1
    assert archive.search_observation_date("star").shape == (2,)
    assert archive.search_instruments("star") == {"HARPS": 1, "UVES": 1}


def test_counts_empty_and_retrieve(fake_eso, tmp_path) -> None:
    archive = RawArchive(eso=fake_eso, instruments=("HARPS", "ESPRESSO"))
    assert archive.search_instruments("star") == {"HARPS": 2, "UVES": 1}
    paths = archive.retrieve("star", "HARPS", tmp_path, calib="raw")
    assert len(paths) == 2
    assert fake_eso.retrievals[-1][2] == "raw"
    assert archive.retrieve_all("star", tmp_path) == {
        "HARPS": [str(tmp_path / "HARPS" / "raw-a"), str(tmp_path / "HARPS" / "raw-b")]
    }
    with pytest.raises(ValueError, match="calib"):
        archive.retrieve("star", calib="bad")
    fake_eso.empty = True
    assert archive.search_instruments("missing") == {}
    assert archive.search_release_date("missing").size == 0
    assert archive.search_observation_date("missing").size == 0
    assert archive.retrieve("missing") == []


def test_legacy_download_methods(fake_eso, tmp_path) -> None:
    archive = RawArchive(eso=fake_eso)
    assert archive.getALLdata("star", downloadPath=tmp_path) == 0
    assert archive.getFEROSdata("star", downloadPath=tmp_path) == 0
    assert archive.getUVESdata("star", downloadPath=tmp_path) == 0
    assert archive.getHARPSdata("star", downloadPath=tmp_path) == 0
    assert archive.getESPRESSOdata("star", downloadPath=tmp_path) == 0
