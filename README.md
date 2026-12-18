# Spiral selection on a screened polar shell

[Ten-page research note](proof.pdf) · [Source and references](proof.md) · [Research record](log.md) · [Selected redacted tool events](trace.jsonl)

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST). Joint proposers, equal shares. 18 December 2026. For review.

A polar field in a spherical shell can escape the tangent plane near the poles. This couples local tilts to the direction of the field far outside the cores. Does a model with full three-dimensional freedom save energy, at the scale that selects a spiral, relative to the best axially symmetric field? The question concerns a screened one-constant model with no prescribed boundary values.

The note derives a surface reduction, optimizes within axial symmetry, and gives a sufficient condition for the unrestricted energy to agree at that order. The condition remains unproved for general near minimizers. The numerical bounds on the transition parameter apply to the axial formula only.

## Reproduce the checks

Tested with Python 3.12.3, python-flint 0.9.0, NumPy 2.5.5, SciPy 1.18.1 and SymPy 1.14.0. Run with assertions enabled in this directory.

```sh
python3 -B verify.py
python3 -B independent.py
python3 -B identities.py
```

- [Verifier](verify.py) / [output](verify.out). Needs only python-flint. Entries in [barriers.json](barriers.json) are integers in thousandths: the two values of d, and the common e, f and g corresponding to α, j and g₀ in Section 8. At 160-bit precision the program checks differential inequalities by ball arithmetic, brackets the core integral with monotone sums, and evaluates 512 odd harmonics of the screened charge energy with a rigorous tail. It also rejects ten bad inputs. A JSON path as first argument checks an alternative input without the negative tests. Failure or an interval budget limit is not a disproof.
- [Independent calculation](independent.py) / [output](independent.out). A boundary-value solve in log radius with different outer cutoffs, a dilation check, and direct integration over the two charge locations using a split angular domain. These floating-point results are diagnostics; they are not used for the rigorous inequalities.
- [Identities](identities.py) / [output](identities.out). Reconstructs the exchange in Cartesian coordinates, checks the integrated boundary term with a uniform field, the conformal factors, the torque primitive, the first 65 zonal moments and the Coulomb test factor.

Neither an accurate coefficient nor a lower-energy texture than one particular trial shape decides the question. The comparator is the infimum over **all** axial fields, including variation through the thickness. Section 1 gives the precise target and Section 7 a conditional route.

Build with Pandoc, pdfLaTeX, newtx, Source Sans Pro and needspace:

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=0.91in -V papersize:a4 -V fontsize=11pt -V colorlinks=true -V fontfamily=newtxtext
```

Tools: OpenAI Codex (gpt-6.3-astra xhigh) for literature searches, derivations, implementation, checks and writing. Python 3.12.3, python-flint 0.9.0 (Arb), NumPy 2.5.5, SciPy 1.18.1, SymPy 1.14.0, Ruff, arXiv, Crossref, NIST DLMF, GitHub CLI, Pandoc, pdfLaTeX and Poppler. One Crossref query was rate limited. Human contributions: supervision and computational resources, 50% each. Text and data under CC BY 4.0; code under Apache-2.0. External works retain their own terms.
