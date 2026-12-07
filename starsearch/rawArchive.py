"""High-level access to observations in the ESO raw-data archive."""

from __future__ import annotations

from collections.abc import Sequence
from pathlib import Path
from typing import Any

import numpy as np
from astropy.table import Table
from astropy.time import Time
from astroquery.eso import EsoClass

from .phase3Archive import _column, _table_or_empty

DEFAULT_RAW_INSTRUMENTS = ("FEROS", "UVES", "HARPS", "ESPRESSO")


class RawArchive:
    """Search and download observations from the ESO raw-data archive.

    Authentication is optional for public data. Pass an ESO username only when
    proprietary observations must be accessed.
    """

    def __init__(
        self,
        user: str | None = None,
        store_password: bool = False,
        *,
        eso: Any | None = None,
        instruments: Sequence[str] = DEFAULT_RAW_INSTRUMENTS,
    ) -> None:
        self.user = user
        self.eso = eso if eso is not None else EsoClass()
        if user is not None:
            self.eso.login(user, store_password=store_password)
        self.eso.ROW_LIMIT = -1
        self.instruments = tuple(item.upper() for item in instruments)

    def search(
        self,
        star: str,
        instrument: str | None = None,
        date: str | Time | float | None = None,
        *,
        cache: bool = True,
    ) -> Table:
        """Return observations, optionally restricted to a date or instrument.

        ``date`` is an inclusive lower bound. A number is interpreted as a
        modified Julian date; strings and :class:`~astropy.time.Time` values are
        parsed by Astropy.
        """
        if not star.strip():
            raise ValueError("star must not be empty")
        filters = {"target": star}
        if instrument is not None:
            filters["instrument"] = instrument.upper()
        table = _table_or_empty(
            self.eso.query_main(column_filters=filters, cache=cache)
        )
        if date is None or len(table) == 0:
            return table
        observations = _column(table, "MJD-OBS", "exp_start")
        try:
            observed_mjd = np.asarray(observations, dtype=float)
        except (TypeError, ValueError):
            observed_mjd = np.asarray(Time(observations).mjd)
        minimum_mjd = float(date) if isinstance(date, (int, float)) else Time(date).mjd
        return table[observed_mjd >= minimum_mjd]

    def search_release_date(self, star: str) -> np.ndarray:
        """Return data-release dates for a target."""
        table = self.search(star)
        if len(table) == 0:
            return np.array([], dtype=str)
        return np.asarray(
            _column(table, "Release_Date", "Release Date", "release_date")
        )

    def search_observation_date(self, star: str) -> np.ndarray:
        """Return observation start times as modified Julian dates."""
        table = self.search(star)
        if len(table) == 0:
            return np.array([], dtype=float)
        values = _column(table, "MJD-OBS", "exp_start")
        try:
            return np.asarray(values, dtype=float)
        except (TypeError, ValueError):
            return np.asarray(Time(values).mjd)

    def search_instruments(self, star: str) -> dict[str, int]:
        """Count raw observations per instrument."""
        table = self.search(star)
        if len(table) == 0:
            return {}
        values, counts = np.unique(
            np.asarray(_column(table, "Instrument", "instrument_name"), dtype=str),
            return_counts=True,
        )
        return {
            str(value): int(count) for value, count in zip(values, counts, strict=True)
        }

    def retrieve(
        self,
        star: str,
        instrument: str | None = None,
        destination: str | Path | None = None,
        date: str | Time | float | None = None,
        calib: str = "none",
    ) -> list[str]:
        """Download raw observations and return their local paths."""
        if calib not in {"none", "raw", "processed"}:
            raise ValueError("calib must be 'none', 'raw', or 'processed'")
        table = self.search(star, instrument=instrument, date=date)
        if len(table) == 0:
            return []
        datasets = np.asarray(_column(table, "Dataset ID", "DP.ID", "dp_id"), dtype=str)
        if destination is not None:
            destination = Path(destination).expanduser()
            destination.mkdir(parents=True, exist_ok=True)
        result = self.eso.retrieve_data(
            datasets,
            destination=str(destination) if destination else None,
            with_calib=calib,
        )
        return [] if result is None else [str(path) for path in result]

    def retrieve_all(
        self,
        star: str,
        destination: str | Path | None = None,
        date: str | Time | float | None = None,
        calib: str = "none",
    ) -> dict[str, list[str]]:
        """Download observations into one directory per known instrument."""
        base = Path(destination or ".").expanduser()
        available = self.search_instruments(star)
        return {
            instrument: self.retrieve(
                star,
                instrument,
                base / instrument,
                date,
                calib,
            )
            for instrument in self.instruments
            if instrument in available
        }

    # Compatibility aliases for the pre-1.0 API.
    searchReleaseDate = search_release_date
    searchObservationDate = search_observation_date
    searchInstruments = search_instruments

    def _searchAndDownload(  # noqa: N802
        self, star, instrument, downloadPath=None, date=None, calib="none"
    ):
        self.retrieve(star, instrument, downloadPath, date, calib)
        return 0

    def getALLdata(  # noqa: N802
        self, star, downloadPath=None, date=None, calib="none"
    ):
        self.retrieve_all(star, downloadPath, date, calib)
        return 0

    def getFEROSdata(  # noqa: N802
        self, star, downloadPath=None, date=None, calib="none"
    ):
        return self._searchAndDownload(star, "FEROS", downloadPath, date, calib)

    def getUVESdata(  # noqa: N802
        self, star, downloadPath=None, date=None, calib="none"
    ):
        return self._searchAndDownload(star, "UVES", downloadPath, date, calib)

    def getHARPSdata(  # noqa: N802
        self, star, downloadPath=None, date=None, calib="none"
    ):
        return self._searchAndDownload(star, "HARPS", downloadPath, date, calib)

    def getESPRESSOdata(  # noqa: N802
        self, star, downloadPath=None, date=None, calib="none"
    ):
        return self._searchAndDownload(star, "ESPRESSO", downloadPath, date, calib)


ESOquery = RawArchive

__all__ = ["DEFAULT_RAW_INSTRUMENTS", "ESOquery", "RawArchive"]
