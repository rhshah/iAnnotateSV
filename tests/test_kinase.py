import re

import pandas as pd
import pytest

import AnnotationForKinaseDomain as kda

REF = pd.DataFrame({"name": ["NM_1", "NM_2", "NM_1"], "chrom": ["chrX", "chr1", "chrY"],
                    "strand": ["+", "-", "-"], "txStart": [100, 100, 5000], "txEnd": [1000, 1000, 9000]})
UP = pd.DataFrame({"#chrom": ["chrY", "chrY", "chrY", "chrX", "chrY", "chrY", "chrY"],
                   "chromStart": [5100, 5300, 8000, 200, 6000, 6500, 5000],
                   "chromEnd": [5200, 5400, 9500, 300, 7000, None, 9000],
                   "annotationType": ["domain", "region", "domain", "domain", "domain", "domain", "domain"],
                   "name": ["Protein kinase", "Protein kinase", "Protein kinase", "Protein kinase", "Other", "Other",
                            "Other"]})


def test_kinase_rows_by_chromosome(tmp_path):
    """A transcript name on two chromosomes uses the row on the breakpoint's chromosome; only domains inside that
    row's txStart-txEnd count, in table order (none without a chromEnd, one spanning exactly txStart-txEnd does); the
    strand comes from the name's first row.
    A UniProt file without a column, with a coordinate that is not a whole number in int64's range (a fraction, text,
    a uint64 or a larger number), or with a row whose chromStart is greater than its chromEnd, stops the run naming
    the file."""
    lookup = kda.kinaseLookup(REF, UP)
    for chrom, name, expected in (("chrY", "NM_1", ([0, 4, 6], 9000, 5000)), ("chrX", "NM_1", ([3], 1000, 100)),
                                  ("chr1", "NM_1", (None, None, None)), ("chr2", "NM_2", ([], 1000, 100)),
                                  ("chrY", "NM_9", (None, None, None))):
        assert kda.processData(chrom, name, REF, UP, lookup) == expected
    assert kda.getKinaseInfo("chrY", 5050, "G", "G", "H", "NM_1.3", REF, UP, lookup) == "Kinase Domain Not Included"
    path = tmp_path / "uniprot.txt"
    for bad in (UP.drop(columns="annotationType"), UP.assign(chromStart=100.5), UP.assign(chromEnd="x"),
                UP.assign(chromEnd=10**19), UP.assign(chromStart=10**20), UP.replace({"chromStart": {8000: 9600}})):
        bad.to_csv(path, sep="\t", index=False)
        with pytest.raises(SystemExit, match=re.escape(str(path))):
            kda.run(pd.DataFrame(columns=range(12)), "", "", "", str(path), False)
