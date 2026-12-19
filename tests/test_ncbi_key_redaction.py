"""A rejected NCBI API key is never repeated in errors or logs (PLAN E2E-APIKEY-01)."""

from __future__ import annotations

import logging
from types import SimpleNamespace

import pytest

from viralscan._internal import sra
from viralscan._internal.scripts import ncbi_fetch

KEY = "FAKEKEY0123456789abcdef0123456789abcd"


def _answer(monkeypatch, module, status: int, text: str) -> None:
    response = SimpleNamespace(status_code=status, text=text)
    monkeypatch.setattr(module.requests, "get", lambda *a, **k: response)


@pytest.mark.parametrize("padding", [0, 150])  # 150: the key straddles the 200-character cut
def test_efetch_error_redacts_echoed_key(monkeypatch, tmp_path, padding):
    body = f'{{"error":"API key invalid{"x" * padding}","api-key":"{KEY}"}}'
    _answer(monkeypatch, ncbi_fetch, 400, body)
    with pytest.raises(ncbi_fetch.NCBIFetchError) as info:
        ncbi_fetch.fetch_reference(
            ["NC_001669.1"],
            tmp_path / "out",
            email="a@example.org",
            api_key=KEY,
            cache_dir=tmp_path / "cache",
        )
    message = str(info.value)
    assert KEY[:8] not in message
    assert "NC_001669.1" in message and "HTTP 400" in message


@pytest.mark.parametrize(
    "fetch", [ncbi_fetch.fetch_genbank, lambda a, **k: ncbi_fetch._fetch_one(a, **k)]
)
def test_unexpected_payload_redacts_key(monkeypatch, tmp_path, fetch):
    _answer(monkeypatch, ncbi_fetch, 200, f'{{"api-key":"{KEY}"}}')
    with pytest.raises(ncbi_fetch.NCBIFetchError, match="Unexpected") as info:
        fetch("NC_001669.1", cache_dir=tmp_path, email="a@example.org", api_key=KEY)
    assert KEY not in str(info.value)


def test_sra_error_redacts_echoed_env_key(monkeypatch):
    monkeypatch.setenv("NCBI_API_KEY", KEY)
    _answer(monkeypatch, sra, 400, f'{{"error":"API key invalid","api-key":"{KEY}"}}')
    with pytest.raises(sra.SraError, match="HTTP 400") as info:
        sra._get_text(sra.EUTILS + "esearch.fcgi", {"db": "gds"})
    assert KEY not in str(info.value)


@pytest.mark.parametrize("via_env", [False, True])
def test_padded_key_is_stripped_and_redacted(monkeypatch, tmp_path, via_env):
    padded = f"  {KEY}\r\n"
    sent = []

    def get(url, params, timeout):
        sent.append(params["api_key"])
        return SimpleNamespace(status_code=400, text=f'{{"api-key":"{KEY}"}}')

    monkeypatch.setattr(ncbi_fetch.requests, "get", get)  # sra shares this requests module
    monkeypatch.setenv("NCBI_API_KEY", padded)
    with pytest.raises(ncbi_fetch.NCBIFetchError, match="HTTP 400") as info:
        ncbi_fetch.fetch_reference(
            ["NC_001669.1"],
            tmp_path / "out",
            email="a@example.org",
            api_key=None if via_env else padded,
            cache_dir=tmp_path / "cache",
        )
    with pytest.raises(sra.SraError, match="HTTP 400") as sra_info:
        sra._get_text(sra.EUTILS + "esearch.fcgi", {"db": "gds"})
    assert sent == [KEY, KEY]
    assert KEY not in str(info.value) + str(sra_info.value)
    assert ncbi_fetch.redact_key(f"bad key {KEY}.", padded) == "bad key <redacted>."


def test_urllib3_debug_url_redacts_key(caplog):
    with caplog.at_level(logging.DEBUG, logger="urllib3.connectionpool"):
        logging.getLogger("urllib3.connectionpool").debug(
            '%s "GET %s"', "https://eutils", f"/efetch.fcgi?id=1&api_key={KEY}&tool=ViralScan"
        )
    assert KEY not in caplog.text
    assert "api_key=<redacted>&tool=ViralScan" in caplog.text
