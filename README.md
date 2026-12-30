# An upper bound for the Barnard–Steinerberger autocorrelation constant

**[Zhan Xu](https://orcid.org/0009-0002-0896-5096) · Research note v1.0.0 · 30 December 2026**

**Upper bound** $C_{1c} \leq 205371/500000 = 0.410742$.

[Read the proof](bound.pdf) · [TeX source](bound.tex) · [AI use and contributions](AI_DISCLOSURE.md) · [Public comparison table](https://teorth.github.io/optimizationproblems/constants/1c.html) · [Version DOI](https://doi.org/10.5281/zenodo.25789620)

The proof combines signed trigonometric bounds on arc masses with an annular term in a window inequality on the doubled circle. The bound improves on Coleman's 0.4107533 entry in the 30 December 2026 table by 0.0000113.

## Reproduce the checks

From this directory use Python 3.11 or later. The checks use only the standard library and require no network connection.

~~~sh
python -B -O -S verify.py
python -B -I -O -S audit.py
python -B -O -S controls.py
~~~

| Check | Expected outcome |
|---|---|
| [Integer polynomials](verify.py) and [Bernstein subdivision](polynomial.py) | 26 minorants, 1,264 pieces, 1,440 subboxes. Smallest reported margin at least 4,641 in units of 10⁻⁹. |
| [Trigonometric interpolation](audit.py) | 56,850 intervals. Smallest reported margin at least 500 in units of 10⁻⁹. |
| [Negative controls](controls.py) | 18 deliberately invalid cases rejected. |

Compare the results with the [recorded output](replay.txt). The margins measure slack in the contradiction inequalities. Both verifiers read the supplied proof.json. The optional [search](generate.py) uses NumPy and SciPy and writes candidate.json.

## Licensing and citation

The paper, prose and certificate are under [CC BY 4.0](LICENSE-CC-BY.txt). The Python programs are under the [MIT license](LICENSE-MIT.txt). Please cite [Zhan Xu's research note](CITATION.cff) and specify the version.

Certificate SHA-256: b9c980e0aa82a23306455057f728493a187a1481e3fb370caa9452869032d3e4
