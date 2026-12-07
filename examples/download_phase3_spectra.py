"""Preview and download reduced Phase 3 spectra from the ESO archive."""

from pathlib import Path

from starsearch import Phase3Archive


def main() -> None:
    """Download a filtered set of public HARPS spectra."""
    archive = Phase3Archive()
    target = "HD 41248"
    destination = Path("downloads") / "HD41248" / "HARPS"

    spectra = archive.search_star(
        target,
        instrument="HARPS",
        date="2020-01-01",
        snr=20,
    )
    print(f"{len(spectra)} spectra will be downloaded to {destination}")

    if len(spectra) == 0:
        return

    paths = archive.retrieve(
        target,
        instrument="HARPS",
        date="2020-01-01",
        snr=20,
        destination=destination,
    )
    print(f"Downloaded {len(paths)} files")
    print(*paths, sep="\n")


if __name__ == "__main__":
    main()
