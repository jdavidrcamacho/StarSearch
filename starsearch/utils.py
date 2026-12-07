"""Small utilities shared by the archive clients."""

from __future__ import annotations

from pathlib import Path

from astropy.coordinates import Angle, SkyCoord
from astropy import units as u


def split_str(value: str) -> list[str]:
    """Split a string around backslashes and control characters.

    This retains the behavior of the historical helper while avoiding the old
    shadowing of Python's :class:`str` type.
    """
    controls = {
        "\a": "a",
        "\b": "b",
        "\f": "f",
        "\n": "n",
        "\r": "r",
        "\t": "t",
        "\v": "v",
    }
    result: list[str] = []
    current = ""
    for character in value:
        if character == "\\":
            if current:
                result.append(current)
            current = ""
        elif character in controls:
            if current:
                result.append(current)
            result.append(controls[character])
            current = ""
        else:
            current += character
    result.append(current)
    return result


def remove_planet(name: str) -> str:
    """Remove a conventional planet suffix from a host-star name."""
    for suffix in (" b", " c", " d", " e", " f", " g", " h", " i", " j", " B"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    for suffix in (".01", ".02", ".2"):
        if name.endswith(suffix):
            return name[: -len(suffix)]
    return name


def hms_to_degrees(ra: str | None = None, dec: str | None = None):
    """Convert sexagesimal right ascension and/or declination to degrees."""
    if not ra and not dec:
        return ""
    if ra and dec:
        coordinate = SkyCoord(ra, dec, unit=(u.hourangle, u.deg))
        return str(coordinate.ra.deg), str(coordinate.dec.deg)
    if ra:
        return str(Angle(ra, unit=u.hourangle).degree)
    return str(Angle(dec, unit=u.deg).degree)


def read_target_file(path: str | Path, header: int = 0, column: int = 0) -> list[str]:
    """Read one whitespace- or tab-delimited target-name column."""
    if header < 0 or column < 0:
        raise ValueError("header and column must be non-negative")
    targets: list[str] = []
    for line in Path(path).read_text(encoding="utf-8").splitlines()[header:]:
        fields = line.split("\t") if "\t" in line else line.split()
        if not fields:
            continue
        if column >= len(fields):
            raise ValueError(f"line does not contain column {column}: {line!r}")
        targets.append(fields[column].strip())
    return targets


HMS2deg = hms_to_degrees


def _remove_planet(_self, name: str) -> str:
    """Compatibility wrapper for the historical two-argument helper."""
    return remove_planet(name)
