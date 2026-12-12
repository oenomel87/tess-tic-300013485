# Secondary depth across 33 TESS sectors

[한국어 분석](README.ko.md) · [Project overview](../README.md) · [Statistics](results/summary.csv)

The late increase in the blended aperture is sensitive to how nearby stars are modeled. Both intervals show a secondary dip. The evidence for a change in TIC 300013485 itself remains inconclusive.

![Secondary profiles in electrons per second and differences in secondary-to-primary ratios](results/comparison.png)

The top panels show mean light lost in 30-minute bins, with separate vertical scales. The lower panel compares the later eight sectors (S87–96) with the earlier 25 (S1–13 and S27–39). Positive changes indicate a larger secondary dip relative to the primary. These intervals measure sector-to-sector scatter under each method. All methods use the same observations.

| Measurement | Earlier | Later | Change [central 95% bootstrap range] |
|---|---:|---:|---:|
| Original aperture | 0.161 | 0.290 | +0.128 [+0.045, +0.211] |
| 3×3 pixels | 0.196 | 0.244 | +0.048 [−0.0002, +0.106] |
| 5×5 pixels | 0.194 | 0.243 | +0.048 [+0.003, +0.094] |
| Three sources, Gaussian width 0.55 pixel | 0.233 | 0.214 | −0.019 [−0.066, +0.029] |
| Primary difference image as template | 0.197 | 0.221 | +0.024 [−0.016, +0.064] |
| Template plus two neighbors | 0.219 | 0.194 | −0.024 [−0.065, +0.018] |

## Interpretation

The 5×5 sum still shows an increase, but the two catalog positions are about one pixel apart. In the three-source fit, the mean secondary loss attributed to TIC 300013485 changes from 1.122 to 1.043 electrons/s. The component at TIC 300013489 changes from −0.173 to +0.266 electrons/s. A negative loss means the estimate is above baseline. The fitted components can trade flux when the model is imperfect. These residuals do not establish a second variable star.

In sectors 90 and 94, the original aperture loses 1.080 and 1.225 electrons/s at secondary. The fit assigns 1.361 and 1.098 electrons/s to TIC 300013485 and 0.582 and 1.045 to TIC 300013489. Model amplitudes estimate total source losses and cannot be added directly to compare with a partial aperture. A position-dependent detector response and pointing corrections would help test this simplified model.

## Measurements

1. Match the target pixels to valid, unflagged light-curve cadences. Adopt period 5.2145196305 days, epoch BTJD 1326.349316 and phases 0 and 0.5165. Require at least 50 samples on each side at 3–6 hours and 60 within ±1.5 hours. These cuts and the phase differ from the original timing analysis. [Expected event counts](coverage.csv) come from the corresponding light-curve selection. The new sample contains 129 primary and 129 secondary windows.
2. Fit a straight baseline to each pixel 2.6–6 hours on either side. Measure mean missing flux within ±1.25 hours. The original pixel mask reproduces the SAP loss within 0.000017 electrons/s. Subtract the median difference outside the central 7×7 square for the 3×3 and 5×5 sums.
3. Use [Gaia DR3 positions](positions.csv) at epoch 2016.0, propagated to the sector midpoint. For source 5280724176618264192 use TIC proper motion (+7.267, +46.336 mas/yr). Fit pixel-integrated Gaussian profiles at TIC 300013485, 300013489 and 300013484 with a tilted background over 7×7 pixels. Repeat with widths 0.45, 0.55 and 0.65 pixel. Also project the secondary onto the sector mean primary difference image, alone or jointly with two neighbors.
4. Average events within each sector. For aperture and Gaussian measurements divide secondary by primary within each sector. Template coefficients already refer to the primary. Resample sectors within each time group 30,000 times with equal weight. The intervals exclude shared systematic errors. The supplementary permutation test relabels sectors within each CCD, excluding CCD 4 which has no late observations. Time-dependent systematics could violate exchangeability.
5. Of 139 overlapping control phases, 84 yielded an absolute change at least as large as the three-source fit at TIC 300013485, versus three for SAP. These counts are descriptive. The phase windows overlap and the time split was selected after inspection.

## Reproduction

From the repository root with the [project dependencies](../requirements.txt) installed, run the following commands. The extension can run independently of the original analysis. It needs about 1.6 GiB for FITS inputs and reuses shared files. The 27 additional pixel files are stored separately so they do not enter the original six-sector code.

```sh
python pixel33/fetch.py
python pixel33/extract.py
python pixel33/summarize.py
python pixel33/profiles.py
python pixel33/check.py
python pixel33/figure.py
```

The fetcher combines [light curves](../inputs.tsv) and [pixel products](inputs.tsv), skips infrared queries, and checks 66 unique FITS files against SHA-256 and embedded checksums where present. Use `--offline` with the fetcher to validate an existing copy. Outputs go to `output/pixel33/`. The checker compares five CSVs exactly. Numerical libraries can change the last digits.

- [Events](results/events.csv) and [sectors](results/sectors.csv) contain flux losses in electrons/s. Fractions, template coefficients and ratios are dimensionless. The suffixes 45, 55 and 65 specify Gaussian widths in hundredths of a pixel.
- [Summary](results/summary.csv) gives sector averages, bootstrap limits, CCD-matched contrasts and sensitivity to excluding sectors. The ratio rows and secondary template coefficients correspond to the figure.
- [Phase controls](results/control_phases.csv) give late minus early losses, with the measured phase last. [Profiles](results/profiles.csv) give mean losses around each dip.

Data credits and the [AI assistance disclosure](../README.md#ai-assistance) apply to this exploratory analysis.
