from support import MINI_TABLE
import helper as hp


def test_to_one_based_is_idempotent():
    """A second conversion shifts every start by another base (D3), so a table converted twice annotates wrongly."""
    once = hp.ToOneBased(hp.ReadFile(MINI_TABLE))
    assert hp.ToOneBased(once).equals(once)
    assert once.loc[once['#name'] == 'ENST00000318522', 'txStart'].item() == 42169353
