"""Compatibility exports for Astroquery's supported ESO client.

StarSearch versions before 1.0 vendored a copy of this client. Keeping the
implementation in Astroquery ensures endpoint, authentication, and TAP changes
are maintained upstream.
"""

from astroquery.eso import Conf, Eso, EsoClass

__all__ = ["Conf", "Eso", "EsoClass"]
