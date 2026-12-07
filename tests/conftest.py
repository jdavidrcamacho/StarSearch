"""Shared offline ESO test doubles and archive tables."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.table import Table


class FakeEso:
    """Small in-memory replacement for Astroquery's network client."""

    def __init__(self) -> None:
        self.ROW_LIMIT = 50
        self.logins: list[tuple[str, bool]] = []
        self.retrievals: list[tuple[list[str], str | None, str | None]] = []
        self.empty = False

    def login(self, user: str, store_password: bool = False) -> None:
        """Record an authentication request."""
        self.logins.append((user, store_password))

    def list_surveys(self) -> list[str]:
        """Return representative Phase 3 collections."""
        return ["HARPS", "FEROS"]

    def query_surveys(self, surveys=None, target=None, cache=True) -> Table:
        """Return reduced records and implement survey filtering."""
        del target, cache
        if self.empty:
            return None
        table = Table(
            {
                "ARCFILE": ["a.fits", "b.fits", "c.fits"],
                "Instrument": ["HARPS", "HARPS", "FEROS"],
                "Date Obs": [
                    "2018-01-01T00:00:00",
                    "2022-01-01T00:00:00",
                    "2023-01-01T00:00:00",
                ],
                "SNR (spectra)": np.ma.array([10.0, 40.0, 30.0]),
            }
        )
        if surveys is None:
            return table
        names = [surveys] if isinstance(surveys, str) else surveys
        return table[np.isin(table["Instrument"], names)]

    def query_main(self, column_filters=None, cache=True) -> Table:
        """Return raw records and implement instrument filtering."""
        del cache
        if self.empty:
            return None
        table = Table(
            {
                "Dataset ID": ["raw-a", "raw-b", "raw-c"],
                "Instrument": ["HARPS", "HARPS", "UVES"],
                "MJD-OBS": [57000.0, 59000.0, 60000.0],
                "Release_Date": ["2016-01-01", "2021-01-01", "2024-01-01"],
            }
        )
        instrument = (column_filters or {}).get("instrument")
        return table if instrument is None else table[table["Instrument"] == instrument]

    def retrieve_data(self, datasets, destination=None, with_calib=None) -> list[Path]:
        """Record a download request and return representative paths."""
        names = [str(item) for item in datasets]
        self.retrievals.append((names, destination, with_calib))
        base = Path(destination or ".")
        return [base / name for name in names]


@pytest.fixture
def fake_eso() -> FakeEso:
    """Return a fresh in-memory ESO service."""
    return FakeEso()
