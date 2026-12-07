"""High-level access to reduced spectra in the ESO Phase 3 archive."""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from datetime import datetime
from pathlib import Path
from typing import Any

import numpy as np
from astropy.table import Table
from astropy.time import Time
from astroquery.eso import EsoClass

from .utils import read_target_file

DEFAULT_INSTRUMENTS = ("FEROS", "HARPS", "ESPRESSO")


def _table_or_empty(result: Table | None) -> Table:
    return result if result is not None else Table()


def _column(table: Table, *names: str):
    for name in names:
        if name in table.colnames:
            return table[name]
    raise KeyError(f"none of the expected columns are present: {', '.join(names)}")


def _observation_mjd(table: Table) -> np.ndarray:
    values = _column(table, "Date Obs", "t_min")
    try:
        return np.asarray(values, dtype=float)
    except (TypeError, ValueError):
        return np.asarray(Time(values).mjd)


def _filter_table(table: Table, date: str | Time | None, snr: float | None) -> Table:
    if len(table) == 0:
        return table.copy()
    keep = np.ones(len(table), dtype=bool)
    if date is not None:
        keep &= _observation_mjd(table) >= Time(date).mjd
    if snr is not None:
        values = np.ma.filled(
            np.ma.asarray(_column(table, "SNR", "SNR (spectra)", "snr"), dtype=float),
            np.nan,
        )
        keep &= values >= float(snr)
    return table[keep]


class Phase3Archive:
    """Search and download reduced spectra from the ESO Phase 3 archive.

    Public searches and downloads do not require authentication. Supply an ESO
    username only when access to proprietary data is required.
    """

    def __init__(
        self,
        user: str | None = None,
        store_password: bool = False,
        *,
        eso: Any | None = None,
        instruments: Sequence[str] = DEFAULT_INSTRUMENTS,
    ) -> None:
        self.user = user
        self.eso = eso if eso is not None else EsoClass()
        if user is not None:
            self.eso.login(user, store_password=store_password)
        self.eso.ROW_LIMIT = -1
        self.instruments = tuple(item.upper() for item in instruments)

    @property
    def surveys(self) -> list[str]:
        """Return the Phase 3 collections currently advertised by ESO."""
        return list(self.eso.list_surveys())

    def search_star(
        self,
        star: str,
        instrument: str | Sequence[str] | None = None,
        date: str | Time | None = None,
        snr: float | None = None,
        *,
        cache: bool = True,
    ) -> Table:
        """Return reduced spectra matching target, instrument, date, and S/N."""
        if not star.strip():
            raise ValueError("star must not be empty")
        surveys = instrument if instrument is not None else list(self.instruments)
        result = self.eso.query_surveys(surveys=surveys, target=star, cache=cache)
        return _filter_table(_table_or_empty(result), date, snr)

    def search_instruments(self, star: str, phase3: bool = True) -> dict[str, int]:
        """Count observations per instrument in reduced or raw data."""
        if phase3:
            table = _table_or_empty(self.eso.query_surveys(target=star))
        else:
            table = _table_or_empty(
                self.eso.query_main(column_filters={"target": star})
            )
        if len(table) == 0:
            return {}
        values, counts = np.unique(
            np.asarray(_column(table, "Instrument", "instrument_name"), dtype=str),
            return_counts=True,
        )
        return {
            str(value): int(count) for value, count in zip(values, counts, strict=True)
        }

    def search_instrument_spectra(
        self, star: str, instrument: str | None = None
    ) -> dict[str, int]:
        """Count reduced spectra for one instrument or the configured defaults."""
        table = self.search_star(star, instrument=instrument)
        requested = (instrument.upper(),) if instrument else self.instruments
        if len(table) == 0:
            return {name: 0 for name in requested}
        column = np.asarray(_column(table, "Instrument", "instrument_name"), dtype=str)
        return {name: int(np.count_nonzero(column == name)) for name in requested}

    def search_observation_date(
        self, star: str, instrument: str | None = None
    ) -> np.ndarray:
        """Return observation start dates as modified Julian dates."""
        table = self.search_star(star, instrument=instrument)
        if len(table) == 0:
            return np.array([], dtype=float)
        return _observation_mjd(table)

    def retrieve(
        self,
        star: str,
        instrument: str | Sequence[str] | None = None,
        destination: str | Path | None = None,
        date: str | Time | None = None,
        snr: float | None = None,
    ) -> list[str]:
        """Download matching reduced spectra and return their local paths."""
        table = self.search_star(star, instrument=instrument, date=date, snr=snr)
        if len(table) == 0:
            return []
        datasets = np.asarray(_column(table, "ARCFILE", "DP.ID", "dp_id"), dtype=str)
        if destination is not None:
            destination = Path(destination).expanduser()
            destination.mkdir(parents=True, exist_ok=True)
        result = self.eso.retrieve_data(
            datasets, destination=str(destination) if destination else None
        )
        return [] if result is None else [str(path) for path in result]

    def retrieve_all(
        self,
        star: str,
        destination: str | Path | None = None,
        date: str | Time | None = None,
        snr: float | None = None,
    ) -> dict[str, list[str]]:
        """Download matching spectra into one directory per instrument."""
        base = Path(destination or ".").expanduser()
        available = self.search_instruments(star)
        downloaded: dict[str, list[str]] = {}
        for instrument in self.instruments:
            if instrument in available:
                downloaded[instrument] = self.retrieve(
                    star,
                    instrument=instrument,
                    destination=base / instrument,
                    date=date,
                    snr=snr,
                )
        return downloaded

    def retrieve_file(
        self,
        filename: str | Path,
        header: int = 0,
        column: int = 0,
        destination: str | Path | None = None,
        date: str | Time | None = None,
        snr: float | None = None,
    ) -> dict[str, dict[str, list[str]]]:
        """Download spectra for every target in a text file."""
        base = Path(destination or ".").expanduser()
        return {
            star: self.retrieve_all(star, base / star, date=date, snr=snr)
            for star in read_target_file(filename, header, column)
        }

    def summary(
        self,
        star: str,
        instrument: str | Sequence[str] | None = None,
        date: str | Time | None = None,
        snr: float | None = None,
        *,
        include_files: bool = False,
    ) -> str:
        """Return a readable summary of matching reduced spectra."""
        table = self.search_star(star, instrument, date, snr)
        lines = [f"*** SUMMARY of {star} ***", f"Total spectra found: {len(table)}"]
        if len(table) == 0:
            return "\n".join(lines)
        instruments = np.asarray(
            _column(table, "Instrument", "instrument_name"), dtype=str
        )
        snrs = np.ma.filled(
            np.ma.asarray(_column(table, "SNR", "SNR (spectra)", "snr"), dtype=float),
            np.nan,
        )
        for name in np.unique(instruments):
            values = snrs[instruments == name]
            finite = values[np.isfinite(values)]
            line = f"{name}: {values.size} spectra"
            if finite.size:
                line += (
                    f"; quadrature S/N={np.sqrt(np.sum(finite**2)):.1f}"
                    f"; range={np.min(finite):.1f}–{np.max(finite):.1f}"
                )
            lines.append(line)
        if include_files:
            files = _column(table, "ARCFILE", "DP.ID", "dp_id")
            dates = _column(table, "Date Obs", "t_min")
            lines.append("\nDataset\tInstrument\tObservation date\tS/N")
            lines.extend(
                f"{file}\t{inst}\t{obs_date}\t{value}"
                for file, inst, obs_date, value in zip(
                    files, instruments, dates, snrs, strict=True
                )
            )
        return "\n".join(lines)

    def summarize_targets(
        self,
        stars: Iterable[str],
        instrument: str | Sequence[str] | None = None,
        date: str | Time | None = None,
        snr: float | None = None,
        *,
        include_files: bool = False,
    ) -> tuple[str, list[str]]:
        """Summarize targets and return the report plus targets with no spectra."""
        reports: list[str] = []
        missing: list[str] = []
        for star in stars:
            report = self.summary(
                star, instrument, date, snr, include_files=include_files
            )
            reports.append(report)
            if report.endswith("Total spectra found: 0"):
                missing.append(star)
        return "\n\n".join(reports), missing

    # Compatibility aliases for the pre-1.0 API.
    searchStar = search_star
    searchInstruments = search_instruments
    searchInstrumentSpectra = search_instrument_spectra
    searchObservationDate = search_observation_date

    def searchByDate(self, star, instrument=None, date=None):  # noqa: N802
        return self.search_star(star, instrument, date=date)

    def searchBySNR(self, star, instrument=None, SNR=None):  # noqa: N802
        return self.search_star(star, instrument, snr=SNR)

    def getALLdata(  # noqa: N802
        self, star, downloadPath=None, date=None, SNR=None
    ):
        return self.retrieve_all(star, downloadPath, date, SNR)

    def GetInstrumentData(  # noqa: N802
        self, star, instrument, downloadPath=None, date=None, SNR=None
    ):
        return self.retrieve(star, instrument, downloadPath, date, SNR)

    def getFILEdata(  # noqa: N802
        self, filename, header=0, column=0, downloadPath=None, date=None, SNR=None
    ):
        return self.retrieve_file(filename, header, column, downloadPath, date, SNR)

    def summaryStar(  # noqa: N802
        self,
        star,
        instrument=None,
        date=None,
        SNR=None,
        saveFile=False,
        savePath="",
        printFiles=False,
        fromList=False,
    ):
        report = self.summary(star, instrument, date, SNR, include_files=printFiles)
        if fromList:
            print(report, file=fromList)
        elif saveFile:
            output = Path(savePath) / f"{star}_{datetime.now():%Y-%m-%dT%H-%M-%S}.txt"
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text(report + "\n", encoding="utf-8")
        else:
            print(report)
        return report

    def summaryList(  # noqa: N802
        self,
        starList,
        instrument=None,
        date=None,
        SNR=None,
        saveFile=False,
        savePath="",
        dec=None,
        printFiles=False,
    ):
        del dec
        report, missing = self.summarize_targets(
            starList, instrument, date, SNR, include_files=printFiles
        )
        if saveFile:
            output = Path(savePath) / f"summary_{datetime.now():%Y-%m-%dT%H-%M-%S}.txt"
            output.parent.mkdir(parents=True, exist_ok=True)
            output.write_text(report + "\n", encoding="utf-8")
        else:
            print(report)
        return missing

    def summaryFile(  # noqa: N802
        self,
        filename,
        header=0,
        column=0,
        instrument=None,
        date=None,
        SNR=None,
        dec=None,
        saveFile=False,
        savePath=None,
        printFiles=False,
    ):
        stars = read_target_file(filename, header, column)
        return self.summaryList(
            stars, instrument, date, SNR, saveFile, savePath or "", dec, printFiles
        )

    def readFILE(  # noqa: N802
        self, filename, instrument=None, downloadPath=None, date=None, SNR=None
    ):
        del downloadPath
        found: list[str] = []
        missing: list[str] = []
        for star in read_target_file(filename):
            target = (
                found if len(self.search_star(star, instrument, date, SNR)) else missing
            )
            target.append(star)
        return np.asarray(found), np.asarray(missing)


ESOquery = Phase3Archive

__all__ = ["DEFAULT_INSTRUMENTS", "ESOquery", "Phase3Archive"]
