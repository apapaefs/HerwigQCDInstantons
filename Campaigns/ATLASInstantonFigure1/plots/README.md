# Figure 1 overlays

Each PDF contains the five Rivet panels in ATLAS Figure 1 order. The demonstration inputs use the particle-level instanton selection at 13 TeV and a 20 GeV minimum instanton mass. Black points are the reconstructed minimum-bias data digitized from the paper. [Measured points and extraction](../reference/README.md)

| Comparison | Curves | PDF |
| --- | --- | --- |
| `nominal` | Herwig and Sherpa with MPI on and off, with nominal colour reconnection (CR) and showers | [Nominal four-way comparison](examples/nominal.pdf) |
| `raised-veto-on` | Herwig with its nominal shower veto and Sherpa with the raised MPI ceiling, MPI and CR on | [Veto on](examples/raised-veto-on.pdf) |
| `raised-veto-off` | Same Sherpa prediction and Herwig with its additional shower veto disabled, MPI and CR on | [Veto off](examples/raised-veto-off.pdf) |
| `mpi-cr-off` | Herwig with the veto on and off and Sherpa with its nominal shower, MPI and CR off | [MPI and CR off](examples/mpi-cr-off.pdf) |

Two further comparisons use the same inputs. `sherpa-ceilings` compares Sherpa's default MPI ceiling (solid red) to the 10 GeV minimum (dashed red). `veto-off-nominal-sherpa` compares Herwig with its shower veto off to Sherpa with the default ceiling. Both comparisons have MPI and CR on.

The raised Sherpa MPI ceiling is $Q_{\rm MPI}=\max(1/\rho,10\,\mathrm{GeV})$. Its shower starting scale is $\max(1/\rho,2\,\mathrm{GeV})$. All Herwig samples use VariableKKS, Random3 and the angular shower. The Herwig veto switch is `RestrictPhasespace`. [Generator inputs](../cards/README.md)

## Render

Activate Rivet 4.1.2 and YODA 2.1.2, including their Python bindings and Matplotlib. Use Python 3.10 or newer, Poppler's `pdftotext`, and a TeX installation with `pdflatex`, `graphicx`, TikZ and `hyperref`. From the repository root run

```sh
python3 Campaigns/ATLASInstantonFigure1/plots/render.py nominal --output nominal.pdf
python3 Campaigns/ATLASInstantonFigure1/plots/render.py raised-veto-on --output raised-veto-on.pdf
```

The driver checks the nominal density and its statistical uncertainty in every bin against the raw weight sums. It converts each density to a fraction of selected event weight per bin. The denominator includes underflow and overflow. It then runs the plotting scripts produced by `rivet-mkhtml` and arranges the five vector panels with their common legend. Each invocation writes one PDF.

If TeX reports a missing `latex.fmt` after activating a local Rivet installation, check `TEXMFCNF`, `TEXMFHOME` and `TEXINPUTS`. When they point at an absent bundled TeX tree, unset those overrides to use your system TeX distribution.

For a new production, select `QCD_INSTANTON_ATLAS_FIG1:PHI=PAIRNORM`. Merge statistically equivalent independent runs with `rivet-merge --equiv` before rendering. Supply the merged YODAs in a directory using the names in the table below. For the raised-ceiling comparison with the nominal Herwig shower, for example, that directory needs `herwig-mpi-on.yoda.gz` and `sherpa-mpi-10.yoda.gz`.

```sh
python3 Campaigns/ATLASInstantonFigure1/plots/render.py raised-veto-on \
    --inputs my-merged-yodas --output my-comparison.pdf
```

## Inputs

The `inputs/` files contain the nominal raw and normalized histograms for the original Figure 1 runs. The archives for both nominal Sherpa settings also contain generator metadata. Counts below are unweighted. All distributions use nominal event weights.

| YODA basename | Generated | Selected | Settings |
| --- | ---: | ---: | --- |
| `herwig-mpi-on` | 600,000 | 113,888 | MPI on, CR on, shower veto on |
| `herwig-mpi-off` | 600,000 | 189,561 | MPI off, CR on, shower veto on |
| `sherpa-mpi-on` | 500,000 | 52,113 | MPI on, CR on, nominal ceiling |
| `sherpa-mpi-off` | 500,000 | 48,205 | MPI off, CR on |
| `sherpa-mpi-10` | 500,000 | 134,877 | MPI on, CR on, 10 GeV minimum ceiling |
| `herwig-veto-off` | 600,000 | 88,417 | MPI on, CR on, shower veto off |
| `herwig-mpi-cr-off` | 600,000 | 191,550 | MPI off, CR off, shower veto on |
| `herwig-mpi-cr-veto-off` | 600,000 | 182,931 | MPI off, CR off, shower veto off |
| `sherpa-mpi-cr-off` | 500,000 | 50,492 | MPI off, CR off |

For panel (e) the archived runs with the earlier folded definition were replayed using the selected tracks in their original order. The replay checked the folded distribution before substituting the candidate azimuthal estimator. The Sherpa 10 GeV file contains the native `PHI=PAIRNORM` output. The renderer accepts both forms and labels the candidate explicitly. The four other observables use the original Rivet histograms.
