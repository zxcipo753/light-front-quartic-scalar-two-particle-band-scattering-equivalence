# Limiting absorption and cutoff removal in light-front φ⁴₂
## Simple two-particle spectrum and Euclidean Haag–Ruelle band equivalence

Peiwei Wu and Qian Peng  
Preprint v1.0.0 · December 28, 2026  
Corresponding author — [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Exact arithmetic checks](verify.py) · [Repository](https://github.com/zxcipo753/light-front-quartic-scalar-two-particle-band-scattering-equivalence)

## Result and scope

For weak positive coupling $0<g<g_0$ in $1+1$ dimensions, the paper studies the compact two-particle band
$$
5\le H^2-P_{\mathrm{sp}}^2\le7,\qquad 2\mu<\sqrt5<\sqrt7<3\mu.
$$
The reference mass is one and $\mu$ is the physical light mass. On this band each fiber at fixed positive longitudinal momentum has purely absolutely continuous spectrum of multiplicity one. The weighted spectral density has rank one.

Theorem 1 gives a limiting absorption principle for the weighted two-particle compression of the mass-squared resolvent. The relative momenta remain continuous. A sharp cap $N$ restricts Fock degree, and a smooth Gevrey-2 cutoff $\chi(d/\Lambda)$ acts on both sides of the interaction, with $d=\sum_i x_i^{-1}$ including every spectator. Omitted states retain their free kinetic operator. At fixed $b,g$, the weighted operator-norm error in removing the cutoffs is bounded by
$$
C\exp\!\left[-c\min\!\left(\sqrt N,\sqrt{\log\Lambda}\right)\right].
$$
The estimate is uniform up to the real axis from either side. Either cutoff may already be infinite. Equations (5)–(7) specify the weights and the additional error if the mass coefficient varies.

Corollary 1 concerns the uncut Euclidean vacuum. Graphs with identically zero harmonic drops give the exact renormalization $b=1+g c(g)/2$, where $c(g)$ is the reference Wick-square expectation. There is no free zero-mode degree of freedom. The incoming and outgoing two-particle Haag–Ruelle maps each exhaust the band. For either time direction the two-detector products converge strongly on compact positive longitudinal intervals. The closed span of their ranges over these intervals is the same band.

All-energy asymptotic completeness remains open. The boundary estimate does not cover thresholds, a finite momentum grid or an unweighted resolvent.

## Guide to the proof

| Location | Argument |
| --- | --- |
| Sections 1–2 and Appendix A | Form closure including the kinetic term, stability and the high-degree tail |
| Sections 3–5 | Spectator constraints, positive commutator estimates, cutoff errors and the correction in (18a) |
| Sections 6–7 | The current identity (22), rank one and the two-particle range |
| Appendix B | Harmonic zero modes and unitary comparison of translations in the Euclidean vacuum |
| Appendix C | Locality, the wave maps, the band projection (44) and the detector multiplier (46) |

## Check the release

Run these commands from this directory with Python 3.8 or later and assertions enabled.

~~~sh
shasum -a 256 -c SHA256SUMS.txt
OMP_NUM_THREADS=1 python3 -I -B verify.py
~~~

The manifest covers the other six files. The self-contained verifier uses the Python standard library and exits with status 0 on success. It checks finite identities in exact arithmetic, including vertex normalizations, spectator bounds, tree flows, Schur reductions, graph substitutions, current signs and detector products. It does not establish continuum convergence, spectral regularity, locality or scattering completeness. Those arguments are in the paper.

## Rebuild the paper

The release uses pdfLaTeX from TeX Live 2026 with Latin Modern, AMS packages, geometry, enumitem, microtype, xcolor, hyperref and bookmark. The bibliography is included in the source. The following commands build a separate copy in a temporary directory, leaving the released files unchanged.

~~~sh
build_dir=$(mktemp -d)
export SOURCE_DATE_EPOCH=1798459200 FORCE_SOURCE_DATE=1
pdflatex -interaction=nonstopmode -file-line-error -halt-on-error -no-shell-escape -output-directory="$build_dir" main.tex
pdflatex -interaction=nonstopmode -file-line-error -halt-on-error -no-shell-escape -output-directory="$build_dir" main.tex
printf '%s\n' "$build_dir/main.pdf"
~~~

## Citation and license

Peiwei Wu and Qian Peng (2026). *Limiting absorption and cutoff removal in light-front φ⁴₂ — Simple two-particle spectrum and Euclidean Haag–Ruelle band equivalence*. Preprint, version 1.0.0.

[Citation metadata](CITATION.cff) · [Zenodo metadata](.zenodo.json) · [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/)
