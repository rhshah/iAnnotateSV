# About

Who wrote iAnnotateSV, how to cite it, and its licence.

## Citation

[![DOI 10.5281/zenodo.594203](<https://img.shields.io/badge/DOI-10.5281%2Fzenodo.594203-blue.svg>)](<https://doi.org/10.5281/zenodo.594203>)

A manuscript that describes iAnnotateSV, as part of a structural variant detection framework, is in preparation. Until it is published, cite the repository, [github.com/rhshah/iAnnotateSV](<https://github.com/rhshah/iAnnotateSV>). The badge links to the Zenodo archive of the repository.

## Authors

- Author: [Ronak H Shah](<https://github.com/rhshah>).
- Contributors: [Gowtham Jayakumaran](<https://github.com/andurill>) and [Ian Johnson](<https://github.com/ionox0>).
- The [Generate Fusion Peptides](<https://github.com/rhshah/iAnnotateSV/blob/develop/generate_fusion_peptides/README.md>) utility in the repository is by Helen Xie.

Ask a question or report a problem in a [GitHub issue](<https://github.com/rhshah/iAnnotateSV/issues>).

## Acknowledgements

Most of iAnnotateSV is a rewrite of dRanger\_annotate, a MATLAB tool by Mike Lawrence at the Broad Institute. Thanks to Mike Lawrence for sharing his code, and to Michael Berger for his insights into dRanger\_annotate.

## Licence

iAnnotateSV is under the Apache License 2.0: [LICENSE.txt](<https://github.com/rhshah/iAnnotateSV/blob/develop/LICENSE.txt>).

## Third-party licences

- The MSK profile's wording rules and data come from [sv\_annotator](<https://github.com/andurill/sv_annotator>), at commit `de479f1`: the rules that write `Note`, `Annotation`, `Position` and `oncokb_sv_type`, the MSK profile lists, the hg19 cytobands and a test oracle. They are under the MIT License, kept as [`licenses/sv_annotator-LICENSE.txt`](<https://github.com/rhshah/iAnnotateSV/blob/develop/licenses/sv_annotator-LICENSE.txt>). The wheel holds it as `iAnnotateSV/licenses/sv_annotator-LICENSE.txt`.
- [Data files](<https://rhshah.github.io/iAnnotateSV/1.6/reference/data/index.md>) gives the source of each data file.
