# Third-party notices

The MIT license applies to HaploSwift's own source. Third-party components retain their respective licenses. The locally compiled scistreer dependency and the distributed branch-length patch are GPL-3. The installed core includes the text of GPL-3 in licenses/scistreer-GPL-3.txt. See the component list below for details.

- Numbat (MIT; source for the independent core, installed as an R dependency only in the legacy environment) - https://github.com/kharchenkolab/numbat
- hahmmr 1.0.0 (MIT) - https://github.com/kharchenkolab/hahmmr
- CCPhylo 0.9.2 (Apache-2.0) - https://bitbucket.org/genomicepidemiology/ccphylo
- scistreer 1.2.0 (GPL-3) - https://cran.r-project.org/package=scistreer
- STAR / STARsolo (MIT) - https://github.com/alexdobin/STAR
- cellsnp-lite (MIT) - https://github.com/single-cell-genetics/cellsnp-lite
- Eagle2 (GPL-3.0) - https://github.com/poruloh/Eagle
- samtools / bcftools / htslib (MIT/Expat) - https://www.htslib.org

Eagle2 is GPL-3.0. HaploSwift invokes it as a separate executable and does not
link against or redistribute its source. Distributors who bundle Eagle2 must
comply with GPL-3.0 for that component.

The standalone installer links its packed distance reader with the CCPhylo 0.9.2 archive and installs the upstream Apache-2.0 license notice alongside the executable under share/licenses/ccphylo-packed.

The standalone R package in analysis/core derives its inference code, reference
data and R documentation from Numbat 1.5.2. It retains the original package
metadata and MIT copyright notice in analysis/core/inst/upstream.

Helper code adapted from Numbat retains its MIT license. This includes the
SNP pileup and phasing workflow in analysis/patches/p4_eagle/pileup_and_phase_eagle.R.
The univariate Poisson–lognormal quadrature in analysis/patches/pln_fit_reuse/poilog.hpp
comes from hahmmr 1.0.0 and retains its MIT license.
The patch in analysis/patches/nni_branch_lengths/scistreer-1.2.0.patch
modifies scistreer 1.2.0. The patch and patched scistreer are covered by GPL-3.
The installer builds patched scistreer locally. The inference core imports its tree functions in the same R process.
See COPYING and provenance.tsv in the patch directory for the license text and
the upstream source identifier.

Copyright (c) 2022 Teng Gao
Copyright (c) 2023 hahmmr authors
