"""Search and retrieve spectra from the ESO Science Archive."""

from importlib.metadata import PackageNotFoundError, version

from .phase3Archive import Phase3Archive
from .rawArchive import RawArchive

try:
    __version__ = version("starsearch")
except PackageNotFoundError:  # pragma: no cover - source tree without installation
    __version__ = "0+unknown"

__all__ = ["Phase3Archive", "RawArchive", "__version__"]
