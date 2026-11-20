# Reproducing data in "Sediment DNA Records the Critical Transition of Bacterial Communities in the Arid Lake" with a random number generator

**Summary**

- All 168 grey markers of **Figure 5c** (24 per panel, panels St1-St7, page 8 of the PDF) have positions equal to the output of one R program: `set.seed(123)`, then for each panel `runif(12, lo, hi)` for the real parts and `rnorm(12, 0, 0.5)` for the imaginary parts; the second 12 markers of each panel are the mirror images (conjugates) of the first 12.
- 336 of 336 plotted coordinates (168 markers x real and imaginary part) are within 0.0003 axis units of the generated values (largest difference 1.74e-04); the seed and stream start were not fitted.
- The paper presents these markers as the "Eigenvalue distribution of Jacobian matrix" of its fitted gLV model, and uses their real parts to say which stages are stable. It does not say they were drawn from a random generator.
- The sign of the mean real part per stage, which the Results text reads as stable or unstable (St1 negative, St2-St3 positive, St4-St7 negative), equals the sign of the means of the generated draws.

## Paper

Y. Hu, J. Cai, Y. Song, G. Li, Y. Gong, X. Jiang, X. Tang, K. Shao, G. Gao. "Sediment DNA Records the Critical Transition of Bacterial Communities in the Arid Lake". *Microbial Ecology* 87, article 68 (2024). DOI: [10.1007/s00248-024-02365-4](https://doi.org/10.1007/s00248-024-02365-4). Europe PMC: [PMC11082002](https://europepmc.org/article/PMC/PMC11082002).

## Important

Findings discussed in this README file are presented for informational purposes only. Nothing shown or expressed is intended to be an accusation of misconduct against any party, nor should be used in place of an independent investigation by responsible authorities. We believe the material included here is accurate; however, this material has not been independently verified, audited, or tested. We cannot and do not guarantee that it is error-free. Everything here is based on publicly available information, which may be incomplete or in error. Additional information, such as raw data or clarification by the authors, could affect the information presented and any concerns expressed. So far as we know, none of the authors involved in the production of this material have any financial conflicts of interest with the research or researchers discussed.

## Dataset

The paper has no table or spreadsheet for these values; they exist only as the plotted markers of Figure 5c (vector graphics in the PDF). The caption reads: "(c) Eigenvalue distribution of Jacobian matrix for the equilibrium point. In (b) and (c), the blue circles are the average value". The Methods (Model Analyses) say: "To simulate the dynamics of bacterial communities, we adopted the well-known gLV model", that the model parameters are solved from "the bacterial composition data we extracted from the sediment core", and "if the real part of the eigenvalues of the Jacobian matrix are all negative, the states are asymptotically stable". The Results (Species Interactions and Community Stability) state: "the gLV model also inferred the community stability by assessing the real part of eigenvalue of the Jacobian matrix (Fig. 5c)" and "the real parts of eigenvalue were negative in stage1 and passed to positive values in stage2–stage3 and then rebounded to negative values in stage4–stage7". The Discussion concludes "the earlier and later succession stages (stage1 and stage4–stage7) were stable, whereas the intermediate regime (stage2–stage3) was unstable". The Data Availability statement covers only the raw sequence data (accession CRA011047); no eigenvalues, code or seed are given. The Statistical Analyses section says "All analyses and visualizations were performed by R environment (Version 3.2.2, http://www.r-project.org) and Matlab (version 2021b)."

The values compared here are the centre positions of the markers in the PDF, converted to axis units with the figure's own tick marks (`extract_points.py` reads them; `axis_ticks.csv`, `mean_markers.csv` and the main CSV hold the transcription). Nothing in the figure is printed as a number, so there is no printed precision: the PDF positions carry a noise of about 0.001 pt (check 1), and a coordinate counts as reproduced within 0.0003 axis units.

## Finding

```r
set.seed(123)
lo <- c(-2.5, -1.0, -0.7, -2.3, -2.0, -1.5, -2.5)   # lower limit of the real parts, stages St1-St7
hi <- c( 1.5,  2.5,  4.0,  2.0,  1.5,  1.0,  1.5)   # upper limit of the real parts
eig <- NULL
for (st in 1:7) {
  real <- runif(12, lo[st], hi[st])    # 12 real parts
  imag <- rnorm(12, 0, 0.5)            # 12 imaginary parts
  eig <- rbind(eig, data.frame(Stage = paste0("St", st),
                               Real = c(real, real),         # markers 1-12 and their mirror images 13-24
                               Imaginary = c(imag, -imag)))
}
print(aggregate(Real ~ Stage, data = eig, FUN = mean))   # the blue circles' horizontal positions
```

- **Distributions.** Real parts: uniform on the stated range per stage. Imaginary parts: normal with mean 0 and sd 0.5, axis units. Markers 13-24 repeat the real parts and negate the imaginary parts.
- **Stream.** One seed, panels in order, nothing skipped: each panel uses 12 uniforms and then 12 normals (36 uniforms), see Technical notes.
- **Derived values.** The blue "average" circles sit at the mean of the plotted real parts (check 5) and at imaginary part 0; they are not separate draws.
- The 14 range limits and the scale 0.5 were read off the figure (the free fits in check 3 return them as round numbers); the seed 123 and the stream positions were not fitted.
- The paper does not say these values were simulated or drawn at random.

`python replay.py` ends with: `336 of 336 plotted coordinates reproduced within 0.0003 axis units (168 markers x real and imaginary part)`. `Rscript replay.R` prints the same line.

## Published vs generated values

Published = marker position in the PDF converted to axis units; generated = the program above. Selected rows (all 168 are in `compare.csv`, with exact values and differences):

<table>
<tr><th rowspan="2">Panel</th><th rowspan="2">Point</th><th colspan="2">Real (axis units)</th><th colspan="2">Imaginary (axis units)</th></tr>
<tr><th>published</th><th>generated</th><th>published</th><th>generated</th></tr>
<tr><td>St1</td><td>1</td><td>-1.3497</td><td>-1.3497</td><td>+0.2304</td><td>+0.2305</td></tr>
<tr><td>St1</td><td>2</td><td>+0.6532</td><td>+0.6532</td><td>-0.6326</td><td>-0.6325</td></tr>
<tr><td>St1</td><td>3</td><td>-0.8642</td><td>-0.8641</td><td>-0.3436</td><td>-0.3434</td></tr>
<tr><td>St1</td><td>12</td><td>-0.6867</td><td>-0.6867</td><td>-0.9835</td><td>-0.9833</td></tr>
<tr><td>St1</td><td>13</td><td>-1.3497</td><td>-1.3497</td><td>-0.2306</td><td>-0.2305</td></tr>
<tr><td>St1</td><td>24</td><td>-0.6867</td><td>-0.6867</td><td>+0.9832</td><td>+0.9833</td></tr>
<tr><td>St3</td><td>1</td><td>+2.6378</td><td>+2.6379</td><td>-0.6327</td><td>-0.6327</td></tr>
<tr><td>St3</td><td>13</td><td>+2.6378</td><td>+2.6379</td><td>+0.6327</td><td>+0.6327</td></tr>
<tr><td>St7</td><td>1</td><td>-1.0925</td><td>-1.0924</td><td>+0.2597</td><td>+0.2597</td></tr>
<tr><td>St7</td><td>12</td><td>-0.2590</td><td>-0.2590</td><td>-0.3260</td><td>-0.3260</td></tr>
<tr><td>St7</td><td>13</td><td>-1.0925</td><td>-1.0924</td><td>-0.2598</td><td>-0.2597</td></tr>
<tr><td>St7</td><td>24</td><td>-0.2590</td><td>-0.2590</td><td>+0.3259</td><td>+0.3260</td></tr>
</table>

## Figure overlays

Red ring: a published marker the generator reproduces. Black `+`: the generated value, at the marker's real and imaginary position. Grey ring: a marker that is not reproduced (none in this figure; `python make_overlays.py`).

![Figure 5: 168 of 168 points reproduced](overlays/figure_5_overlay.png)

Figure 5 of Hu et al. 2024 (CC BY 4.0), with markers added.

![Figure 5, panel St5 close-up: 24 of 24 points reproduced](overlays/figure_5_zoom_st5.png)

Figure 5 of Hu et al. 2024 (CC BY 4.0), with markers added (close-up of panel St5).

## Supporting observations (`python checks.py`)

1. **Noise of the PDF.** The axis tick marks lie on an exact grid but deviate from a straight line by up to 0.0017 pt (8.6e-05 axis units) on the real axis and 0.0003 pt on the imaginary axes, so a tolerance of 0.0003 axis units is about the size of the file's own rounding.
2. **Conjugate pairs.** Markers 13-24 have exactly the real parts of markers 1-12 (difference 0) and imaginary parts that are their negatives (largest deviation 2.6e-04 axis units).
3. **Real parts, free fit.** Fitting lo and width freely to each panel's 12 real parts against the uniforms returns -2.5/4.0, -1.0/3.5, -0.7/4.7, -2.3/4.3, -2.0/3.5, -1.5/2.5 and -2.5/4.0 (residuals under 7e-05).
4. **Imaginary parts, free fit.** The slope against the generated normals is 0.50000-0.50003 in every panel, the intercept within 1e-04 of 0.
5. **Blue circles.** Each circle sits at the mean of the 24 plotted real parts (largest difference 1.0e-04) and at imaginary part 0 (largest 2e-05). The means are -0.1025, +0.1243, +1.2502, -0.0930, -0.5860, -0.1580 and -0.2849 for St1-St7.
6. **Sign pattern.** The signs of those means are - + + - - - -, the pattern the Results text describes. The shares of markers with a positive real part are 0.42, 0.50, 0.83, 0.50, 0.25, 0.33 and 0.42.
7. **Stream use.** 252 uniforms in all, 36 per panel, one seed.
8. **Chance.** If the 168 values were independent, the chance that all fall within the tolerance of a recipe with a fixed seed is of the order 10^-613 (rough; the range limits and scale were read off the figure).

## Not explained

- The figure carries no printed digits, so the match is at the PDF's coordinate precision, not at a printed precision. The screen's own first report fitted only the imaginary parts (stream positions 6-17, 24-35, ... in the normal stream) as an affine image and counted none as exact (hence the "0 of" counts in the Generator details table below, which applies a float-precision tolerance to PDF positions); the real parts and the round parameters were found here.
- The screen also reported a second block of 12 per panel for St5-St7 (the black ring drawn around each marker, with the same stream positions); it was not compared separately here, and each marker is counted once.
- How the values came to be in the figure is not known. The paper says the eigenvalues come from the fitted gLV Jacobian; eigenvalues computed from a fitted Jacobian would not be expected to equal `runif` and `rnorm` draws of a fixed seed.
- Figure 4's caption says "showing 12 classes", which suggests a 12-class model, while each panel of Figure 5c has 24 markers (12 conjugate pairs). The paper does not say why.

## Open checks

- The paper's gLV parameters and the Jacobian were not available (no supplementary data or code), so the eigenvalues could not be recomputed.
- Other panels of Figure 5 and other figures were not tested here beyond the automated screen, which reported only this match on the page.
- No earlier version (thesis, preprint) by the authors was searched for.

## Technical notes

- R's default generator (Mersenne Twister, inversion for normals) is used: one uniform is a 32-bit word times 2^-32; each normal consumes two uniforms.
- Per panel the stream is 12 uniforms (real parts), then 24 uniforms forming 12 normals (imaginary parts). In the normal stream of the screen's report these are positions 6-17 of panel 1, 24-35 of panel 2, and so on in steps of 18 up to 114-125 (uniform positions 0-11 of each 36 hold the real parts).
- The PDF positions are in page points from the top-left corner, so the page y axis points down; the tick-mark calibration absorbs the sign.

## Status

- Found with `rngdetect` version 0.1.0 (PMC Open Access PDF figure screen, 2026-11-18).
- Reviewer verdict: *pending*.
- The authors and the journal have not been contacted.
- This repository documents a reproducible numerical match and does not establish how or why the values entered the paper.

## About this reproduction

> This repository documents one paper. A short script reproduces values that the paper
> presents as data or results exactly from a standard random-number generator with a
> well-known seed. The scripts are self-contained (NumPy, and MATLAB/GNU Octave or R where the
> authors probably used that language), so you do not need to trust any detection tool: run
> them and compare the output with the published values.
>
> The match was replayed independently and reviewed against the paper's text. The scripts and
> this write-up were prepared with AI assistance (Claude Sonnet 5.5); `replay.py` fails unless every
> cell it reports as reproduced equals the published value, and any published cell that does
> not reproduce is listed under "Not explained".
>
> **Reading it.** A reproduced column shows that the published numbers equal a generator's
> output. It does not show how they got there. There can be innocent explanations, such as a
> placeholder table left in by mistake, a disclosed simulation we missed, or undisclosed
> anonymisation. The sections above state what the paper says about the values and what is
> still unexplained.

<!-- rngdetect-kit:start -->
## Generator details

Every block the `rngdetect` screen matched in this paper, with the call that regenerates it.
`rngdetect_replay_kit/` replays each block in a fresh session and checks it cell by cell against the
published values (`published_values.csv` gives each value's sheet and cell). The kit is
written automatically from the screen's fits and covers only those blocks; the sections above
cover the rest of the reproduction.

| block | where | Python (NumPy) | MATLAB / R | stream positions | values reproduced |
|---|---|---|---|---|---|
| F1B1 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam4' | — (R's generator) | R: `set.seed(123)`, then `90.32785970477883 + -9.088959410742122 * rnorm(18)` | 6–17 | 0 of 11 |
| F1B2 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam4' | — (R's generator) | R: `set.seed(123)`, then `148.16710093365694 + -9.088842557173182 * rnorm(36)` | 24–35 | 0 of 12 |
| F1B3 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam4' | — (R's generator) | R: `set.seed(123)`, then `206.00675573210216 + -9.088367856763671 * rnorm(54)` | 42–53 | 0 of 11 |
| F1B4 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam4' | — (R's generator) | R: `set.seed(123)`, then `263.8459427216547 + -9.088843978851484 * rnorm(72)` | 60–71 | 0 of 11 |
| F1B5 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam4' | — (R's generator) | R: `set.seed(123)`, then `321.68502461719953 + -9.088970310326214 * rnorm(90)` | 78–89 | 0 of 11 |
| F1B6 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam4' | — (R's generator) | R: `set.seed(123)`, then `379.52416571898397 + -9.08948593962089 * rnorm(108)` | 96–107 | 0 of 11 |
| F1B7 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam4' | — (R's generator) | R: `set.seed(123)`, then `437.3637222088517 + -9.089226831865016 * rnorm(126)` | 114–125 | 0 of 11 |
| F1B8 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam5' | — (R's generator) | R: `set.seed(123)`, then `321.6846619049458 + -9.088494483261139 * rnorm(90)` | 78–89 | 0 of 11 |
| F1B9 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam5' | — (R's generator) | R: `set.seed(123)`, then `379.52416298014475 + -9.089497568194133 * rnorm(108)` | 96–107 | 0 of 11 |
| F1B10 | https://pmc-oa-opendata.s3.amazonaws.com/PMC11082002.2/PMC11082002.2.pdf [page 8], y 'p8-fam5' | — (R's generator) | R: `set.seed(123)`, then `437.3637513626052 + -9.088484963939695 * rnorm(126)` | 114–125 | 0 of 12 |

- **Stream positions** are 0-based draws after seeding. A block starting at position *k* takes
  the values that follow the first *k* draws; the code draws through the block's last position
  and keeps the block's slice (see `replay.py` and `replay.R`).
- **Consecutive blocks.** Blocks under one seed whose positions follow on from each other are
  consistent with one run of the generator drawing them in order.
<!-- rngdetect-kit:end -->

## Files

| file | contents |
|---|---|
| `README.md` | this write-up |
| `Microbial-Ecology-2024-PMC11082002-10.1007--s00248-024-02365-4-jacobian-eigenvalue-figure.csv` | the 168 marker positions (page points) read from the PDF |
| `axis_ticks.csv`, `mean_markers.csv` | tick-mark positions and the blue circles' positions |
| `extract_points.py` | reads the three CSVs from the PDF in `sources/` (needs PyMuPDF) |
| `replay.py` | NumPy-only regeneration and comparison; writes `compare.csv` |
| `replay.R` | the same in base R |
| `checks.py` | the supporting observations |
| `compare.csv` | published, generated and difference for every coordinate |
| `make_overlays.py`, `overlays/` | draws the reproduced markers and generated values on Figure 5c (needs PyMuPDF and matplotlib) |
| `requirements.txt` | `numpy`, `pymupdf`, `matplotlib` |
| `rngdetect_replay_kit/` | the `rngdetect` replay kit: `published_values.csv` (each matched value with its sheet and cell), `replay.py`, `replay.R`, and the `compare.csv` they write |

## Run

```
pip install -r requirements.txt
python replay.py
python checks.py
python make_overlays.py
Rscript replay.R
cd rngdetect_replay_kit && python replay.py && Rscript replay.R
```

**Funding stated** (Funding). "This work was funded by the National Key R&D Program of China (Grant No. 2019YFA0607100), the National Natural Science Foundation of China (U2003205), and The third Xinjiang Scientific Expedition (2022xjkk1504)."
