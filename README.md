# The Biological Foundations of the Macroeconomy

*Regeneration, Accumulation, and the Cost of Adjustment*

**Nazar Sotiriadi** · [ORCID 0009-0006-1116-896X](https://orcid.org/0009-0006-1116-896X) · 19 December 2026

> **Preprint. This manuscript has not been peer reviewed.**

[![DOI for reproduction materials v1.0.0](https://zenodo.org/badge/DOI/10.5281/zenodo.25417627.svg)](https://doi.org/10.5281/zenodo.25417627) · Reproduction materials [v1.0.0](https://github.com/Theclimateguy/Biological-foundation-of-macroeconomy/releases/tag/v1.0.0)

[Read the paper (PDF)](article.pdf) · [LaTeX source](article.tex) · [Mathematical appendices](proofs.tex) · [Citation](CITATION.cff)

A nut can feed a family today or grow into a tree that feeds its descendants. Which features of capital accumulation follow from that biological trade-off? Which depend on how we measure the stock, divide the harvest, and learn from one another?

![Feedback between ecological limits, household strategies, sharing, imitation, labor allocation, food output, and regeneration](figures/cycle.png)

## Main results

- **Measuring capital.** With gross output, harvest, and calendar time fixed, Theorem 1 gives a necessary and sufficient condition for a constant depreciation rate. Two groves can have the same sustainable harvest at every viable density and differ in whether they satisfy this condition.
- **Adjustment costs.** Theorem 2 separates the cumulative consumption shortfall into a term for the initial stock and a term for the initial distribution of work schedules. In this family of models, a common change in regeneration speed leaves the gap between two communities unchanged when they start with the same stock and share the other parameters. Appendix C characterizes when the underlying identity holds.
- **Strategy diversity.** Even with identical means and variances of time spent gathering, communities can experience very different losses. Section 6 traces the difference to a skill that is initially rare.
- **Nonlinear harvesting.** Appendix D derives an upper bound on long-run consumption for a single stock when switching between harvest regimes is costless.

The numerical examples illustrate a theoretical model. They are not observations of actual communities. The shortfall is signed, so food above the benchmark offsets earlier deficits.

## Reproduce the paper

The repository includes the three figures in [vector PDF and PNG](figures/). To build the paper, run the following command from the repository root with XeLaTeX and a full TeX Live installation.

```sh
sh build.sh
```

The two-pass build writes `build/article.pdf`. The checked-in PDF uses Times New Roman, Arial, Georgia, and STIX Two Math. [The style file](style.tex) provides alternative fonts. Substitutions can change pagination.

### Numerical examples and figures

The calculations were run with Python 3.12.13. They require no external datasets.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python figures.py
.venv/bin/python nonlinear.py
.venv/bin/python audit.py
```

| Script | What it checks | Output |
| --- | --- | --- |
| [figures.py](figures.py) and [cycle.py](cycle.py) | Equation (8) against numerical integration in exponential coordinates for two stocks, two groves, and two communities | [Figures](figures/) and [eight runs](results.json) |
| [nonlinear.py](nonlinear.py) | Stationary and mixed optima in Appendix D, including four cycles of decreasing amplitude | [Numerical bounds](nonlinear.json) |
| [audit.py](audit.py) | Direct integration of pairwise imitation flows, 32 additional parameter draws, and the loss gap at four regeneration speeds | [Independent numerical checks](audit.json) |

[Model parameters](parameters.json) specify the examples. To reproduce Table 1, select the records with `x0 = 0.4` in [results.json](results.json). The two terms of (8) are `initial_stock_term` and `composition_term`. Their sum is `limit`, while `integrated` is the accumulated shortfall at time 600. Table entries in the manuscript are typeset separately.

### Optional algebra checks

With Lean and Lake installed, the following commands check nine lemmas in the pinned Mathlib environment. These lemmas cover selected algebraic and differentiation steps. The convergence and optimality arguments are given in the paper.

```sh
cd formal
lake exe cache get
lake env lean -DwarningAsError=true Accumulation.lean
lake env lean -DwarningAsError=true Separation.lean
```

## Suggested citation

Sotiriadi, N. (2026). *The Biological Foundations of the Macroeconomy: Regeneration, Accumulation, and the Cost of Adjustment*. Preprint, 19 December. [GitHub repository](https://github.com/Theclimateguy/Biological-foundation-of-macroeconomy).
