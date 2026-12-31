"""The columns a run appends after the 1.3.0 columns of `_functional.txt` and `_Annotated.txt`, in this order (spec
section 4, "Output rule"): the facts, always written, then the MSK profile's columns (sv_annotator's names), written
with a profile that has the MSK wording."""

FACT = ["svtype", "cdna1", "cdna2", "cytoband1", "cytoband2", "oncokb_known_fusion", "oncokb_oncogenic",
        "oncokb_highest_level", "oncokb_source"]
PROFILE = ["Note", "Annotation", "Position", "oncokb_sv_type"]
