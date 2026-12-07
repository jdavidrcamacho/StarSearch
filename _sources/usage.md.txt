# Usage

## Reduced spectra

```python
from starsearch import Phase3Archive

archive = Phase3Archive()
table = archive.search_star(
    "HD 41248", instrument="HARPS", date="2015-01-01", snr=20
)
print(archive.summary("HD 41248", instrument="HARPS"))
```

The date is an inclusive lower bound. The signal-to-noise threshold is applied
to ESO's `SNR` field (called `SNR (spectra)` by older archive responses). An
empty query returns an empty Astropy table.

## Raw observations

```python
from starsearch import RawArchive

archive = RawArchive()
table = archive.search("HD 41248", instrument="HARPS", date=57000.0)
```

Numeric raw-data dates are modified Julian dates. ISO-formatted strings and
Astropy `Time` objects are also accepted.

## Downloads and authentication

Downloads are explicit:

```python
archive.retrieve("HD 41248", instrument="HARPS", destination="downloads")
```

For proprietary data, construct the client with an ESO username. Astroquery
will prompt for the password unless it was previously stored:

```python
archive = Phase3Archive(user="your-eso-username")
```

Do not put archive passwords in scripts or repository files.
