"""Summarize several public ESO targets from a text file."""

from pathlib import Path

from starsearch import Phase3Archive
from starsearch.utils import read_target_file


def main() -> None:
    """Read the bundled target list and print an archive summary."""
    filename = Path(__file__).with_name("targets.txt")
    archive = Phase3Archive()
    report, missing = archive.summarize_targets(read_target_file(filename))
    print(report)
    if missing:
        print(f"No reduced spectra found for: {', '.join(missing)}")


if __name__ == "__main__":
    main()
