# Digitized ATLAS Figure 1 data

[atlas-figure1-data.tsv](atlas-figure1-data.tsv) contains the 119 black minimum-bias data markers in the upper panels of Figure 1. The horizontal extent is the published bin width. The `y` column is the published fraction per bin. The plotting code uses the marker heights directly and masks bins without a published point. The vertical statistical error bars could not be resolved in the upper panels, so the uncertainty columns are empty. [ATLAS paper, Figure 1](https://arxiv.org/pdf/2611.22092v1#page=4) · [ATLAS public results](https://atlas.web.cern.ch/Atlas/GROUPS/PHYSICS/PAPERS/STDM-2021-01/)

| Observable | Data points | Bin width |
| --- | ---: | ---: |
| Track multiplicity | 23 | 1 |
| Scalar sum of track transverse momenta | 5 | 2 GeV |
| Event mean track pseudorapidity | 34 | 0.125 |
| Event mean absolute track-pair pseudorapidity separation | 38 | 0.0625 |
| Pairwise azimuthal width | 19 | 0.025 rad |

The MC comparison for panel (e) uses all distinct track pairs in stored order. With $M=N(N-1)/2$ pairs, the event observable is the population standard deviation of the signed, wrapped pairwise angle differences divided by $\sqrt M$. ATLAS describes a standard deviation over track pairs. The detailed implementation and track ordering in the experimental calculation remain unconfirmed. [ATLAS observable definitions](https://arxiv.org/pdf/2611.22092v1#page=3)

To repeat the extraction, download the linked v1 PDF and use Python 3.10+ with `pypdf`. The script checks the PDF checksum, calibrates each panel against its major tick marks and checks both edges of each plotted bin. The five panels are on page four of the PDF.

```sh
python3 Campaigns/ATLASInstantonFigure1/reference/digitize_atlas.py \
    2611.22092v1.pdf --output digitized.tsv
```
