# A 5.21452-day signal near TIC 300013485

[한국어 설명](README.ko.md) · [Timing estimates](results/timing.csv) · [Source comparison](results/location.csv)

**Citizen science research note, 12 December 2026.** I welcome independent tests of the source position, corrections and references to earlier identifications. The proposed eclipsing binary classification remains provisional. I make no priority claim.

## Prior work and the question

Jamila Serena Taaki (2024), [*Signal models and computational methods for robust exoplanet detection*](https://hdl.handle.net/2142/125605), University of Illinois Urbana-Champaign, [Table A.3](https://www.ideals.illinois.edu/items/132684/bitstreams/440088/data.pdf#page=217), lists a 5.22-day planet candidate in TIC **300013489**. Its reported epoch differs by about 2.7 hours from the prediction here. The relationship between these signals is uncertain.

Could both dips arise near TIC **300013485**, about 22.5 arcseconds away? The reference position is Gaia DR3 5280724172322159872, RA 107.021803°, Dec −67.659779°. An unresolved neighbor could produce similar data.

![Folded blended light curves and aligned difference images with independent scales](results/signal.png)

The white circle marks the proposed source and the orange cross the TESS target. The figure uses an initial period of 5.21453 days. The timing fit below uses native two-minute samples.

## Evidence and limits

- **Timing.** A fit to three observing intervals in 33 sectors gives 5.2145196 days and a primary epoch of BTJD 1326.34932. The central 95% range from 2,000 within-interval sector resamples is 5.2145114–5.2145284 days. Systematic uncertainties may extend beyond this range.
- **Secondary dip.** Estimated delays past phase 0.5 are 1.94, 2.01 and 2.12 hours. A phase scan found a flux deficit in 32 sectors at its maximum near phase 0.515. None of 10,000 independently shifted sector trials matched the peak. This conditional test omits the original target and period search.
- **Position.** Gaussian weights of width 16 arcseconds favor TIC 300013485 over TIC 300013489 for 25/25 primary and 19/22 secondary images. The secondary count falls to 17/22 for 21 arcseconds. These are related measurements. The interpolated peak positions do not establish an astrometric error radius.
- **Interpretation.** Two uniform disks on an eccentric orbit fit better than the circular case under the same depth constraint. The primary depth constraint (0.178 ± 0.020 in fractional flux) comes from these same data. Radius ratios are degenerate. The infrared comparison samples only 21 and 20 points near the two predicted centers and depends on window width.
- **Selection.** An exploratory screen began with 1,000 Sector 1 targets. After removing 21 planet host or TOI matches and 15 further binary matches, 964 remained. This package reproduces the selected target follow-up. It does not rerun that screen or the literature search.

## Reproduce the follow-up

To rerun the measurements, use a clean directory with Python 3.9. The fetch step contacts MAST and IRSA and requires about 360 MiB of input storage.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python scripts/fetch.py
python scripts/verify485_controls.py
python scripts/neighbor485_report.py
python scripts/report.py
python scripts/check.py
```

[Input manifest](inputs.tsv) lists relative names, SHA-256 hashes for 39 FITS products and archive URLs. The two live IRSA queries have variable headers and no fixed hash. Use `python scripts/fetch.py --offline` to validate existing files. Archive changes and numerical libraries can affect replication.

Generated files are in `output/` and `output/validation/`. The reference tables in `results/` and the figure are frozen snapshots. The checker compares the nine tables exactly and reports differences for inspection. The optional `python scripts/verify485.py` compares templates and flux channels.

| Reference CSV | Measurement |
|---|---|
| events | Blended depth in percent from ten-minute bins, 262 events |
| native_events | Template lag in minutes and depth in percent for 259 events with stricter coverage |
| timing | Period and epoch in days, secondary delays in hours, bootstrap limits |
| pixels | Difference flux in electrons per second for three aperture sizes |
| location | Weighted difference flux by TIC suffix and Gaussian width in arcseconds |
| phase_scan | Mean deficit in percent at each trial phase |
| model_comparison | Conditional model fits and weighted residual costs |
| oc | Primary timing residuals in minutes |
| ir_check | WISE W1 photometry, time offsets in hours and visit-relative magnitude |

## Data and disclosure

TESS is funded by NASA’s Science Mission Directorate. [MAST](https://archive.stsci.edu/missions-and-data/tess/) supplies SPOC products. [IRSA](https://irsa.ipac.caltech.edu/) supplies NASA-funded WISE (UCLA and JPL/Caltech) and NEOWISE (JPL/Caltech) data. Additional checks include [Gaia DR3](https://gea.esac.esa.int/archive/), [TESS EBs](https://tessebs.villanova.edu/0300013485) and [VSX via VizieR](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=B/vsx/vsx). Catalog non-matches cannot establish novelty.

ChatGPT and Codex assisted extensively with data acquisition, coding, statistical analysis, literature searches, interpretation and writing. This independent work has not undergone peer review.
