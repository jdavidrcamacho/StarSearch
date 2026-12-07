"""Tests for the reduced-spectra archive wrapper."""

from __future__ import annotations

import numpy as np
import pytest
from astropy.table import Table

from starsearch.phase3Archive import Phase3Archive


def test_constructor_and_surveys(fake_eso) -> None:
    archive = Phase3Archive("observer", True, eso=fake_eso)
    assert fake_eso.ROW_LIMIT == -1
    assert fake_eso.logins == [("observer", True)]
    assert archive.surveys == ["HARPS", "FEROS"]


def test_search_filters_date_and_snr(fake_eso) -> None:
    archive = Phase3Archive(eso=fake_eso)
    table = archive.search_star("HD 41248", date="2020-01-01", snr=35)
    assert list(table["ARCFILE"]) == ["b.fits"]
    with pytest.raises(ValueError, match="must not be empty"):
        archive.search_star(" ")


def test_current_eso_snr_column(fake_eso) -> None:
    original_query = fake_eso.query_surveys

    def query_with_current_schema(**kwargs):
        table = original_query(**kwargs)
        table.rename_column("SNR (spectra)", "SNR")
        return table

    fake_eso.query_surveys = query_with_current_schema
    archive = Phase3Archive(eso=fake_eso)
    assert len(archive.search_star("HD 41248", snr=35)) == 1
    assert "quadrature S/N=" in archive.summary("HD 41248")


def test_tap_mjd_column(fake_eso) -> None:
    def tap_query(**kwargs):
        del kwargs
        return Table(
            {
                "ARCFILE": ["old.fits", "new.fits"],
                "instrument_name": ["HARPS", "HARPS"],
                "t_min": [57000.0, 60000.0],
                "snr": [10.0, 20.0],
            }
        )

    fake_eso.query_surveys = tap_query
    archive = Phase3Archive(eso=fake_eso)
    assert list(archive.search_star("star", date="2020-01-01")["ARCFILE"]) == [
        "new.fits"
    ]
    assert list(archive.search_observation_date("star")) == [57000.0, 60000.0]


def test_empty_search_and_counts(fake_eso) -> None:
    archive = Phase3Archive(eso=fake_eso)
    assert archive.search_instruments("HD 41248") == {"FEROS": 1, "HARPS": 2}
    assert archive.search_instruments("HD 41248", phase3=False) == {
        "HARPS": 2,
        "UVES": 1,
    }
    assert archive.search_instrument_spectra("HD 41248", "HARPS") == {"HARPS": 2}
    fake_eso.empty = True
    assert len(archive.search_star("missing")) == 0
    assert archive.search_instruments("missing") == {}
    assert archive.search_instrument_spectra("missing", "HARPS") == {"HARPS": 0}
    assert archive.search_observation_date("missing").size == 0


def test_observation_dates_and_summary(fake_eso) -> None:
    archive = Phase3Archive(eso=fake_eso)
    dates = archive.search_observation_date("HD 41248", "HARPS")
    assert dates.shape == (2,)
    report = archive.summary("HD 41248", include_files=True)
    assert "Total spectra found: 3" in report
    assert "quadrature S/N=" in report
    assert "a.fits\tHARPS" in report


def test_retrieve_and_retrieve_all(fake_eso, tmp_path) -> None:
    archive = Phase3Archive(eso=fake_eso, instruments=("HARPS", "ESPRESSO"))
    paths = archive.retrieve("HD 41248", "HARPS", tmp_path / "single")
    assert len(paths) == 2
    assert (tmp_path / "single").is_dir()
    all_paths = archive.retrieve_all("HD 41248", tmp_path / "all")
    assert list(all_paths) == ["HARPS"]
    fake_eso.empty = True
    assert archive.retrieve("missing") == []


def test_file_operations_and_compatibility(fake_eso, tmp_path, capsys) -> None:
    targets = tmp_path / "targets.txt"
    targets.write_text("header\nHD41248\nmissing\n", encoding="utf-8")
    archive = Phase3Archive(eso=fake_eso, instruments=("HARPS",))
    downloads = archive.retrieve_file(targets, header=1, destination=tmp_path)
    assert set(downloads) == {"HD41248", "missing"}
    report, missing = archive.summarize_targets(["HD41248"])
    assert "HD41248" in report
    assert missing == []
    assert "Total spectra" in archive.summaryStar("HD41248")
    assert "SUMMARY" in capsys.readouterr().out
    output = archive.summaryStar("HD41248", saveFile=True, savePath=tmp_path)
    assert "Total spectra" in output
    assert list(tmp_path.glob("HD41248_*.txt"))
    assert archive.summaryList(["HD41248"]) == []
    assert archive.summaryFile(targets, header=1) == []
    found, not_found = archive.readFILE(targets)
    assert set(found) == {"header", "HD41248", "missing"}
    assert not_found.size == 0


def test_legacy_search_aliases(fake_eso, tmp_path) -> None:
    archive = Phase3Archive(eso=fake_eso)
    assert len(archive.searchByDate("star", "HARPS", "2020-01-01")) == 1
    assert len(archive.searchBySNR("star", "HARPS", 20)) == 1
    assert archive.GetInstrumentData("star", "HARPS", downloadPath=tmp_path)
    result = archive.getALLdata("star", downloadPath=tmp_path)
    assert "HARPS" in result
    assert np.asarray(archive.searchObservationDate("star")).size == 3
