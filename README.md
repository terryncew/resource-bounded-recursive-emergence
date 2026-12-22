# Resource-Bounded Recursive Emergence

A process can create a structure that changes which tasks are possible
later, without changing the underlying laws. This paper gives a
finite-horizon certificate for that effect and an executable reversible
reaction-network example: with the same initial inventory and fixed
routing, a preformed high-activity catalyst enables a downstream
threshold that the low-activity comparator does not reach. The controls
identify exactly when that separation disappears.

[Check the certificate and reproduce the model](#reproduce).

**Preprint.** Terrynce White, independent researcher, San Ramon, California, USA.

DOI: [10.5281/zenodo.24884413](https://doi.org/10.5281/zenodo.24884413) (Version 1.0, published 2026-12-06). Zenodo record: https://zenodo.org/records/24884413

Cite as: White, T. (2026). Resource-Bounded Recursive Emergence: Finite-Horizon Certification of Preparation-Dependent Transformations (Version 1.0). Zenodo. https://doi.org/10.5281/zenodo.24884413

## What this is

A structure produced by an earlier process can change the transformations accessible in a later task without changing the underlying dynamical laws. This paper formulates a finite-horizon certificate that separates bounded task accessibility, conditional readiness, formation cost and lifecycle expenditure.

The certificate combines known probabilistic and resource-accounting ingredients. It does not assert a new microscopic law.

A reversible mass-action cascade provides a quantitative witness. With identical initial inventory and fixed routing, a preformed high-activity catalyst enables a downstream concentration threshold that the low-activity comparator cannot reach. Rational bounds certify threshold crossing before time 0.5943 and persistence through time 20, including severance of catalytic transfer at time 0.7.

The controls matter as much as the result. Rerouting eliminates the separation. Direct buffer delivery can achieve ignition without the upstream catalyst. The paper does not claim spontaneous formation, universal efficiency, or a new physical interaction. It establishes conditional, interface-dependent accessibility in a specified model.

This is a preprint. It is not peer-reviewed. No journal acceptance is claimed.

## Contents

- `Resource_Bounded_Recursive_Emergence.pdf` — the manuscript (7 pages).
- `Resource_Bounded_Recursive_Emergence.tex` — the manuscript source.
- `cascade.pdf` — Figure 1 (numerical trajectories).
- `code/verify.py` — the verification script (exact rational arithmetic plus ODE integration).
- `code/compare.py` — compares verification output against the reference.
- `code/requirements.txt` — Python dependencies.
- `data/verification.json` — reference verification output.
- `CITATION.cff` — citation metadata for the preprint (DOI 10.5281/zenodo.24884413).
- `LICENSE` — MIT License for the verification software (`code/`).
- `SHA256SUMS` — checksum manifest for every file in this repository.

## Reproduce

Requirements: Python 3.11 or later, NumPy, SciPy, Matplotlib (for figure only); pdfLaTeX with standard LaTeX packages for source compilation. Tested with Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8. Install dependencies from `code/requirements.txt` in an isolated environment. From the repository root:

```
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python code/verify.py > reproduced.json
OPENBLAS_NUM_THREADS=1 python -O code/verify.py > reproduced_opt.json
python code/compare.py data/verification.json reproduced.json
python code/compare.py reproduced.json reproduced_opt.json
```

Expected: 205 executed checks including exact arithmetic, ODE solver success, work-balance, numerical control and convergence checks. This is not a count of independently proven theorems. The exact ignition bound is 61786666619/125000000000 + 1/10 < 0.5943. Floating-point numerical receipts may vary across architectures; the comparison script checks exact structural/rational entries and numerical agreement to tolerances. To regenerate the figure, run `python code/verify.py --plot` (this replaces cascade.pdf; do not do so before verifying the frozen manifest). Compile the source twice with `pdflatex -interaction=nonstopmode -halt-on-error Resource_Bounded_Recursive_Emergence.tex`.

## Provenance

The Zenodo archive `RESOURCE_BOUNDED_RECURSIVE_EMERGENCE_R2_PREPRINT_MIT_LICENCE_REV.zip` (SHA-256 `17adf5ecfb89fe4e4ac852fb7126e4fb914e2122a672722c0e440cea2935ebf1`, 406,777 B) contains the same manuscript, source, figure, code, data, and manifest files as this repository, byte for byte, with two differences: this repository's README was updated after deposit to add the DOI, citation, licences, AI-use note, and a plain-language overview, and this repository adds the MIT `LICENSE` file and `CITATION.cff`. `SHA256SUMS` here covers every file in this repository; the archive carries its own manifest for the files it contains.

## Licences

Manuscript, figures and data: CC BY 4.0.

Verification software (`code/`): MIT License. See `LICENSE`.

## AI use

The author conceived and directed the research. Google Gemini (Neon) and OpenAI GPT tools assisted in formalization, code generation, simulation, drafting, adversarial review and revision. AI-generated review and computational reproduction are not human peer review. The author is responsible for reviewing and approving all material before public release.
