import pytest

from support import MINI_TABLE
import helper as hp


@pytest.fixture(autouse=True)
def no_oncokb_token(monkeypatch):
    """No test reads the developer's ONCOKB_TOKEN: with one, the goldens (made without it) would differ and the suite
    would call OncoKB (testing.md rule 5)."""
    monkeypatch.delenv('ONCOKB_TOKEN', raising=False)


@pytest.fixture
def ref_mini():
    """The three-transcript hg38 Ensembl table, as `main` loads a reference."""
    return hp.ExtendPromoterRegion(hp.ToOneBased(hp.ReadFile(MINI_TABLE)), 3000)
