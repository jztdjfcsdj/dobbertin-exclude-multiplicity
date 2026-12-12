# Dobbertin exclude multiplicities

**AI-assisted mathematical research artifact — version 1.0; not peer reviewed or formally verified.**

[Read the mathematical manuscript (PDF)](paper/manuscript.pdf) · [LaTeX source](paper/manuscript.tex) · [Verification record](evidence/run_checks.txt) · [Literature and review notes](REVIEW.md)

For `m >= 1`, let `q = 2^m`, `N = q^5`, and let `F(x) = x^(q^4 + q^3 + q^2 + q - 1)` on the field of `N` elements. The manuscript proves, using cited mathematical results and finite exact computational certificates, that for every point `(a,b)` outside the graph of this APN function:

- the ordered number of triple representations is strictly greater than `N/10000`;
- equivalently the unordered exclude multiplicity is strictly greater than `N/60000`;
- if `a != 0`, the stronger ordered bound `N/1000` holds in the original coordinates.

Consequently every APN function CCZ-equivalent to `F` has Hamming distance at least `floor(N/60000)+2` from any distinct APN function on the same space. The uniform lower bound is CCZ-invariant; the stronger nonzero-coordinate bound is not asserted for arbitrary affine images.

The work addresses the Dobbertin-family case of [Open Problem 8.1 of Mihaila and Thornburgh](https://doi.org/10.1007/s12095-026-00908-9). It uses [Kölsch's Walsh spectrum preprint, arXiv:2611.18907v1](https://arxiv.org/abs/2611.18907v1) and characteristic-two symmetric-power moments from [Fresán, Sabbah and Yu](https://arxiv.org/abs/1810.06454v5). Those external results are dependencies, not new claims of this project.

## Reproduction

Tested locally with Python 3.13.5, NumPy 2.3.5, SymPy 1.14.0 and mpmath 1.3.0. With these versions installed, run:

```sh
python -m pip install -r requirements.txt
python experiments/run_checks.py
```

Do not use Python optimization (`-O` or `PYTHONOPTIMIZE`). The runner executes all finite proof certificates, checks their expected numerical conclusions and rational endpoint estimates, and runs an independently implemented middle-range check. Output is written to `verification-output/`. The included `evidence/` records are from an actual local run of this runner. The GitHub Actions workflow is supplied for independent remote reproduction; it had not been executed on GitHub at the time of this snapshot.

| File | Role |
|---|---|
| `verify.py` | Integer polynomial minorant and all 8 intermediate-field bounds |
| `small.py` | Exhaustive normalized counts and exact Walsh rearrangement bounds for m=1–4 |
| `origin.py` | Explicit disjoint witness subsets for the cube coset in dimensions 30 and 40 |
| `recheck_middle.py` | Independent polynomial root-count and finite-field middle-range implementation |
| `run_checks.py` | Executes and checks all the above, plus analytic rational endpoints |

The first three scripts preserve the proof programs from the original research handover (with LF line endings); the independent checker and runner are additional verification work. A successful run is evidence for the finite parts of the argument, **not a proof-assistant certificate of the general theorem**. The mathematical proof depends on the cited analytic theorems, including a recent preprint. No optimality or priority claim is made.

## Status and contact

This project is independent, predominantly AI-generated and not affiliated with any institution. Human contributions concern research direction, validation coordination and release management. See [AI_DISCLOSURE.md](AI_DISCLOSURE.md). The general APN single-point modification conjecture and the general power-function alternative of Open Problem 8.1 are not resolved here. Human expert review and final originality assessment remain pending. Feedback and corrections are welcome through GitHub Issues after publication.

Code and original research documents are licensed as described in [LICENSE.md](LICENSE.md). The paper can be rebuilt with `pdflatex manuscript.tex` twice from `paper/` with an AMS-capable TeX distribution.
