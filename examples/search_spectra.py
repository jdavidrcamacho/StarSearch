"""Search the public ESO archive and print a compact result summary."""

from starsearch import Phase3Archive


def main() -> None:
    """Run an online search without downloading any files."""
    archive = Phase3Archive()
    spectra = archive.search_star("HD 41248", instrument="HARPS", snr=20)
    print(f"Found {len(spectra)} HARPS spectra for HD 41248 with S/N >= 20.")
    print(archive.summary("HD 41248", instrument="HARPS", snr=20))


if __name__ == "__main__":
    main()
