# Natural Capital, Social Learning, and the Economic Value of Adaptive Capacity

**Nazar Sotiriadi** · [ORCID 0009-0006-1116-896X](https://orcid.org/0009-0006-1116-896X) · Revised 21 December 2026

> **Preprint. This manuscript has not been peer reviewed.**

[![Zenodo DOI for all versions](https://zenodo.org/badge/DOI/10.5281/zenodo.25417626.svg)](https://doi.org/10.5281/zenodo.25417626) · [Release v1.1.0](https://github.com/Theclimateguy/Biological-foundation-of-macroeconomy/releases/tag/v1.1.0)

[Read the revised English preprint (PDF)](article.pdf) · [LaTeX source](article.tex) · [Mathematical appendices](proofs.tex) · [Citation](CITATION.cff)

A nut can feed a family today or grow into a tree that feeds its descendants. Which features of capital accumulation follow from that biological trade-off? Which depend on how we measure the stock, divide the harvest, and learn from one another?

![Feedback between ecological limits, household strategies, sharing, imitation, labor allocation, food output, and regeneration](figures/cycle.png)

The [archived English preprint](https://github.com/Theclimateguy/Biological-foundation-of-macroeconomy/releases/download/v1.0.0/article.pdf) appeared on 19 December 2026. The current manuscript develops four theorems and six corollaries. The badge above links to the latest archived version. [Zenodo v1.0.0](https://doi.org/10.5281/zenodo.25417627) preserves the original article and its calculations.

The main text follows two villages through recovery. Appendix A covers stock measurement. Appendix B derives the loss formula (8). Appendix C gives the separation criterion (9), diffusion times and Table C1. Appendix D treats nonlinear regeneration. Appendix E derives the assignment bound (10), the effect of sharing and the recovery thresholds. Appendix F examines delayed maturity, loss of the last practitioner and switching costs.

## Main results

- **Measuring capital.** Theorem 1 tests whether a change of stock units preserves gross output, harvest and calendar time while making depreciation constant.
- **Learning and adjustment.** Theorem 2 separates the signed cumulative loss in (8) into stock and distribution terms. For otherwise identical communities starting at the same stock, the gap is invariant to a common change of regeneration speed in the infinite-horizon signed integral. Table C1 checks what changes at finite horizons.
- **Separation.** Theorem 3 characterizes the pointwise identity (9). Corollary 1 gives a sign test and a converse for differentiable distribution potentials.
- **Access and incentives.** Theorem 4 values the surviving full-day routines subject to a minimum stock. Corollaries 2–6 cover imitation, the waiting time for a rare routine to spread, the effect of sharing, finite recovery and idle time. The 4.29% loss compares two optimal assignments without a floor. The ranking under decentralized imitation can reverse.
- **Scope.** Appendix D studies nonlinear harvesting. Appendix F discusses delayed maturity, stochastic loss of a routine and switching costs.

The numerical examples illustrate a theoretical model. They are not observations of actual communities. The shortfall is signed, so food above the benchmark offsets earlier deficits.

## Reproduce the paper

The repository includes the three figures in [vector PDF and PNG](figures/). To build the paper, run the following command from the repository root with XeLaTeX and a full TeX Live installation.

```sh
sh build.sh
```

The three-pass build writes `build/article.pdf`. The checked-in PDF uses Times New Roman, Arial, Georgia, and STIX Two Math. [The style file](style.tex) provides alternative fonts. Substitutions can change pagination.

### Numerical examples and figures

The calculations were run with Python 3.12.13. They require no external datasets.

```sh
python3.12 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python replicate.py
```

The runner executes all five calculations in an isolated folder, checks all five reference outputs and writes JSON and figures to `replicated/`. For individual checks, run `python policy.py` or `python corollaries.py` to print JSON.

| Script | What it checks | Output |
| --- | --- | --- |
| [figures.py](figures.py) and [cycle.py](cycle.py) | Equation (8) against numerical integration in exponential coordinates for two stocks, two groves, and two communities | [Figures](figures/) and [eight runs](results.json) |
| [nonlinear.py](nonlinear.py) | Stationary and mixed optima in Appendix D, including four cycles of decreasing amplitude | [Numerical bounds](nonlinear.json) |
| [audit.py](audit.py) | Direct integration of pairwise imitation flows, 32 additional parameter draws, and the loss gap at four regeneration speeds | [Independent numerical checks](audit.json) |
| [policy.py](policy.py) | Table 2, the separation residual, assignment bounds and capacity thresholds | [Assignment results](policy.json) |
| [corollaries.py](corollaries.py) | All six corollaries, including the sharing thresholds in Table 3 and the finite-horizon comparisons in Table C1 | [Corollary checks](corollaries.json) |

[Model parameters](parameters.json) specify the examples. To reproduce Table 1, select the records with `x0 = 0.4` in [results.json](results.json). The two terms of (8) are `initial_stock_term` and `composition_term`. Their sum is `limit`, while `integrated` is the accumulated shortfall at time 600. Table entries in the manuscript are typeset separately.

### Optional algebra checks

The [Lean files on GitHub](https://github.com/Theclimateguy/Biological-foundation-of-macroeconomy/tree/v1.1.0/formal) check nine algebraic and differentiation steps. They are optional and excluded from the release archives. The paper gives the convergence and optimality arguments.

## Suggested citation

Sotiriadi, N. (2026). *Natural Capital, Social Learning, and the Economic Value of Adaptive Capacity*. Preprint, v1.1.0, 21 December. [Article and replication materials](https://github.com/Theclimateguy/Biological-foundation-of-macroeconomy/releases/tag/v1.1.0).
