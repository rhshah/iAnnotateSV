"""OncoKB lookup, with `urllib.request.urlopen` (the network boundary) replaced.

The fixture is built from the documented schema, not a live response (no token was available):
`SomaticIndicatorQueryResp` in https://www.oncokb.org/api/v1/v2/api-docs?group=Public+APIs, read 2026-12-22.
"""
import io
import json
import urllib.error
import urllib.request

import pytest

from support import FIXTURES
import OncoKB

FIXTURE = FIXTURES / "oncokb" / "structural_variants_response.json"


def serve(monkeypatch, fixture):
    """Answer each POST with one entry per query, in reverse order; return a counter of the POSTs."""
    curated, other = json.loads(fixture.read_text())
    posts = []

    def urlopen(request, timeout):
        posts.append(request)
        assert request.get_header("Authorization") == "Bearer t"
        entries = []
        queries = json.loads(request.data)
        if len(posts) == 1:  # no live call backs the field names and enum, so pin them
            assert queries[0] == {
                "id": "0", "geneA": {"hugoSymbol": "EML4"}, "geneB": {"hugoSymbol": "ALK"},
                "structuralVariantType": "INVERSION", "functionalFusion": True}
        for query in queries:
            genes = (query["geneA"]["hugoSymbol"], query["geneB"]["hugoSymbol"])
            entry = curated if genes == ("EML4", "ALK") else other
            entries.append({**entry, "query": {**entry["query"], "id": query["id"]}})
        return io.BytesIO(json.dumps(entries[::-1]).encode())

    monkeypatch.setattr(urllib.request, "urlopen", urlopen)
    return lambda: len(posts)


def make_failure(monkeypatch, failure):
    """Answer the first POST's first query and fail the second POST; with no token, fail the test on any POST."""
    curated = json.loads(FIXTURE.read_text())[0]
    posts = []

    def urlopen(request, timeout):
        if failure == "no_token":
            pytest.fail("OncoKB was called without a token")
        posts.append(request)
        if len(posts) == 1:
            return io.BytesIO(json.dumps([curated]).encode())
        if failure == "timeout":
            raise TimeoutError("secret-token")
        raise urllib.error.HTTPError(request.full_url, 503, "secret-token", {}, None)

    monkeypatch.setattr(urllib.request, "urlopen", urlopen)


def test_live_in_batches_of_100(monkeypatch):
    """Only this catches queries lost or mismatched across batches, or answers matched by position."""
    calls = serve(monkeypatch, FIXTURE)
    queries = [('EML4', 'ALK', 'INVERSION', True)] + [('A', f'B{i}', 'DELETION', False) for i in range(249)]
    r = OncoKB.annotate(queries, token='t')
    assert r[('EML4', 'ALK', 'INVERSION', True)].known_fusion is True and calls() == 3
    assert r[('EML4', 'ALK', 'INVERSION', True)] == (True, "Oncogenic", "LEVEL_1")
    assert len(r) == 250 and r[('A', 'B248', 'DELETION', False)] == (False, "Unknown", "")


@pytest.mark.parametrize('failure', ['no_token', 'http_503', 'timeout'])
def test_failure_gives_empty_result_and_hides_token(failure, monkeypatch, caplog):
    """Only this catches a failed run that raises, keeps a partial result or logs the token."""
    token = None if failure == 'no_token' else 'secret-token'
    make_failure(monkeypatch, failure)
    queries = [('EML4', 'ALK', 'INVERSION', True)] + [('A', f'B{i}', 'DELETION', False) for i in range(100)]
    assert OncoKB.annotate(queries, token=token) == {}
    assert len(caplog.records) == (0 if failure == 'no_token' else 1) and 'secret-token' not in caplog.text
