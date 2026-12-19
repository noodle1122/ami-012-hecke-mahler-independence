# AMI-012 verification guide

The English [report](paper.pdf) contains the mathematical argument; the [LaTeX source](paper.tex) and [offline-renderable HTML](index.html) contain the same exposition. The accompanying script tests finite exact identities in the proof using arithmetic over integers and fractions, not simulation or floating-point calculations.

## Run the supplied checks

From this directory, with Python 3.10 or later:

    python -I -B checks/verify.py

No packages, network access, or input data are required. The program prints JSON case counts and ends with **All exact finite checks passed.** It reports the following results in the release check:

| Check | Exact cases |
| --- | ---: |
| Signed full-ray and first two jump locations | 804 rational stand-ins; 176,688 coefficient comparisons away from integral equality |
| Bézout isolation of periodic Fourier layers | 42,660 |
| Forward/backward polynomial coefficient comparison | 252 |
| Leading Sylvester resultant coefficient, by determinant and finite differences | 24 |
| One specified negative-exceptional reciprocal model | 9 nonzero instances out of 9 |
| Dyadic inverse samples | 635 |
| Lucas congruences and compatible numerator residues | 90 |
| Explicit first adjacent Lucas/shifted profiles | 4 |
| Symbolic second window inside the first actual Lucas cylinder | 1 |

The script computes the first Lucas pair \((q,Q)=(20,15127)\), including its actual predecessor, then checks shifted pairs \(Q=L_{20}-k\cdot20\) for \(k=0,1,3,7\). Its second-window check uses modular powers and exact rational endpoints without constructing the enormous later denominator or its Lucas number. These checks corroborate the construction but are not the proof of infinite nesting. The nine negative-exceptional resultant values are for one explicitly coded formal periodic ray; they do not verify the general fixed-scale root proof of Theorem 16.

## Check scope and rebuild the PDF

Read §2 for the signed ray; §§4–7 for the algebraic moving-coefficient reduction; §§9–11 for the separate hypotheses of the analytic and fixed-field criteria; and §12 for the precise reciprocal-profile theorem. The latter uses ordinary convergent one-variable Puiseux branches separately at each fixed positive scale, not a family uniform in that scale. Its perturbation is to \(Q\) itself, not to \(Q/A^q\); the required superexponential precision is measured against \(q\), not \(Q\). No finite test proves the Subspace-Theorem applications, analytic elimination, or the asserted algebraic independence. This report is not fully machine-formalized.

The standalone TeX uses the standard article class, geometry, amsmath/amssymb, and hyperref. Use a complete current TeX distribution. For example:

    tectonic paper.tex

Or run a standard LaTeX-to-PDF engine twice to resolve the table of contents. Equivalent builds may differ in PDF metadata and byte layout. The checked-in HTML contains native static MathML and does not load external scripts or fonts. The displayed equations retain their TeX in MathML annotations for inspection.

If available, use the hash list to verify byte integrity of the distributed files:

    sha256sum -c SHA256SUMS.txt

On Windows PowerShell use Get-FileHash with SHA256 on any corresponding file and compare the hexadecimal value. Hashes establish file identity, not mathematical correctness.

[English paper](paper.pdf) · [English HTML](index.html) · [中文摘要](SUMMARY-ZH.md)
