import pytest

from support import MINI_TABLE
import helper as hp


@pytest.fixture
def ref_mini():
    """The three-transcript hg38 Ensembl table, as `main` loads a reference."""
    return hp.ExtendPromoterRegion(hp.ToOneBased(hp.ReadFile(MINI_TABLE)), 3000)
