# The nearest decay channel of a capillary wave

[14-page note](proof.pdf) · [Source](proof.md) · [Selected checks](trace.jsonl)

Fix one parent. Give the daughters opposite twists, keeping momentum conservation exact. Among the upper daughter wavevectors in a specified patch, how often is there no pair close enough in frequency? We ask whether the scaled nearest mismatch has an exponential survival law as the period grows. See Sections 1–2.

The note proves asymptotics of the first two factorial moments and calculates a correction for a weighted pair statistic, for review. These do not determine a void law. In particular the correction $\pi^4/24-1$ applies to Section 10's weight and unit window width; it is not a proposed coefficient for the unweighted survival probability.

## Reproduction

Use Python 3.12 with assertions enabled. For the two rigorous enclosures:

```sh
python -m pip install python-flint==0.9.0
python density.py
python check_void.py
```

- [density.py](density.py) brackets the graph, checks both curvature and the slope used in Section 10, and evaluates the intensity by midpoint quadrature with interval second derivatives. Expected density: between 0.35760510 and 0.35760512.
- [check_void.py](check_void.py) imports the dispersion from density.py. For $N=16,w=3$ all endpoint guesses are checked by ball arithmetic on exact dyadic inputs. Integer unions of circular intervals and a horizontal integration error bound give a survival probability between 0.2865 and 0.2876. No fitted intensity is used.

For the two numerical diagnostics:

```sh
python -m pip install numpy==2.5.5 scipy==1.18.1
python voids.py
python crossings.py
```

- [voids.py](voids.py) uses bisection and integrates vertical multiplicities by an event sweep with wraparound. The two horizontal grid sizes give a consistency check. At $N=16,w=3$ this gives about 0.287037. At $N=256$ it gives about 0.34152. No claim of monotone convergence is made.
- [crossings.py](crossings.py) works instead with lattice differences and the two-curve Jacobian. It solves for intersections numerically and integrates over detunings. At $N=512$ the scaled excess for the weighted statistic is about 3.05521, compared with the predicted limiting 3.05871. Section 10 gives the analytic derivation.

Build the note with Pandoc and TeX Live (including newtx and sourcesanspro):

```sh
pandoc proof.md -o proof.pdf -H layout.tex --pdf-engine=pdflatex -V geometry:margin=1.15in -V papersize:a4 -V fontsize=12pt -V colorlinks=true -V fontfamily=newtxtext
```

## Scope

These are Bloch sectors of a periodic setting, not a model of a specific rigid wall. The question does not require proving a kinetic limit or producing a cascade. Compare the all-triad numerical study at [Zenodo](https://doi.org/10.5281/zenodo.22165649), and the translated annulus discussion in [Schlie, Section 4.2](https://arxiv.org/abs/2611.16769). For Pan and Yue we consulted the indexed abstract. The published [correction](https://zenodo.org/records/14461867) to the annulus variance paper concerns acknowledgments. We checked the stated ensembles, related citations and keywords on lattice points, random translations, capillary triads and quasi-resonances in arXiv, Zenodo, OpenAlex, DataCite, Crossref, Semantic Scholar, Physics Commons and GitHub on 26 December 2026. Index coverage and rate limits restrict the search.

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal proposers including supervision and computing resources. Tools: OpenAI Codex (gpt-6.3-astra xhigh) for research, derivation, code, checks and writing; Python, NumPy, SciPy, mpmath, python-flint, Ruff, Pandoc, TeX Live, Poppler, ImageMagick, Git, GitHub CLI and curl. The trace file holds selected redacted tool summaries and output excerpts, not a full session. Text and data CC BY 4.0; code Apache-2.0.
