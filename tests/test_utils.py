"""Tests for StarSearch utility functions and public imports."""

from __future__ import annotations

import pytest

import starsearch
from starsearch import core
from starsearch.utils import (
    HMS2deg,
    _remove_planet,
    hms_to_degrees,
    read_target_file,
    remove_planet,
    split_str,
)


def test_public_imports() -> None:
    assert starsearch.__version__
    assert core.EsoClass is not None


def test_split_and_planet_names() -> None:
    assert split_str("one\\two\tthree") == ["one", "two", "t", "three"]
    assert remove_planet("HD 1 b") == "HD 1"
    assert remove_planet("TOI-1.01") == "TOI-1"
    assert remove_planet("Sun") == "Sun"
    assert _remove_planet(None, "HD 1 c") == "HD 1"


def test_coordinate_conversion() -> None:
    ra, dec = hms_to_degrees("12:00:00", "-30:00:00")
    assert float(ra) == pytest.approx(180)
    assert float(dec) == pytest.approx(-30)
    assert float(HMS2deg(ra="06:00:00")) == pytest.approx(90)
    assert float(hms_to_degrees(dec="15:00:00")) == pytest.approx(15)
    assert hms_to_degrees() == ""


def test_read_target_file(tmp_path) -> None:
    filename = tmp_path / "targets.txt"
    filename.write_text("name\tkind\nHD41248\tstar\n\n", encoding="utf-8")
    assert read_target_file(filename, header=1) == ["HD41248"]
    assert read_target_file(filename, header=1, column=1) == ["star"]
    with pytest.raises(ValueError, match="non-negative"):
        read_target_file(filename, header=-1)
    with pytest.raises(ValueError, match="does not contain"):
        read_target_file(filename, column=3)
