"""HTTPS downloads for the server (AlphaFold models, UniProt entries)."""

import ssl
import urllib.request

import certifi

# certifi's certificate bundle: some Python builds (e.g. Homebrew's) ship
# without one, so every download from UniProt or AlphaFold would fail.
_SSL = ssl.create_default_context(cafile=certifi.where())


def fetch_url(url: str, timeout: float = 30, **headers) -> bytes:
    """GET `url` and return the body; raises urllib.error.HTTPError / URLError."""
    headers = {"User-Agent": "Mozilla/5.0 (compatible; SAAPedia)", **headers}
    request = urllib.request.Request(url, headers=headers)
    with urllib.request.urlopen(request, timeout=timeout, context=_SSL) as response:
        return response.read()
