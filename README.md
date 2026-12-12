# A 5.21452-day signal near TIC 300013485

[한국어 설명](README.ko.md) · [Timing estimates](results/timing.csv) · [Source comparison](results/location.csv)

**Citizen science research note, 12 December 2026.** I welcome independent tests of the source position, corrections and references to earlier identifications. The proposed eclipsing binary classification remains provisional. I make no priority claim.

Across 33 sectors, the fitted period is **5.2145196 days**. The shallower dip follows the midpoint between deeper dips by about two hours. The [depth and position tests](depth_offset/README.md) show that the relationship depends on how the measurements are made. An intrinsic increase in secondary depth remains unconfirmed.

> **12 December 2026 · Submitted to VSX for review**
>
> I submitted TIC 300013485 (2MASS J07080524-6739355) to the [AAVSO International Variable Star Index (VSX)](https://vsx.aavso.org/vsx/) as an eclipsing binary candidate. Light from neighboring stars leaves both the source of the signal and its intrinsic amplitude uncertain.

## Why two stars appear in this analysis

Every 5.21 days the light measured around **TIC 300013489** dips, then dips again more gently about 2 hours past the halfway point to the next cycle. The TESS aperture collects light from several stars. Its catalog label tells us where to retrieve the observations, but the star that faded could be a neighbor.

In an eclipsing binary, two stars take turns blocking part of each other’s light. The two dips can differ in depth because the stars can have different surface brightnesses and overlap by different amounts. Here, the light lost during both dips appears strongest near **TIC 300013485**. The two catalog entries identify positions being compared. They are not the proposed two components of the binary.

## Prior work and the question

**The TESS pipeline already detected this signal.** The question here is where the two dips originate and whether one eclipsing system could account for both.

Taaki registered [TIC 300013489.01 on ExoFOP](https://exofop.ipac.caltech.edu/tess/target.php?id=300013489) on 9 December 2022 as a planet candidate with a period of 5.22 ± 0.05 days. Jamila Serena Taaki (2024), [*Signal models and computational methods for robust exoplanet detection*](https://hdl.handle.net/2142/125605), University of Illinois Urbana-Champaign, [Table A.3](https://www.ideals.illinois.edu/items/132684/bitstreams/440088/data.pdf#page=217), lists a 5.22-day planet candidate in TIC **300013489**. The registered epoch (BJD 2459040.63 ± 0.05 days) differs from our prediction by about 2.60 hours. The similar periods and timing suggest a possible match, though the association remains uncertain.

Could both dips arise near TIC **300013485**, about 22.5 arcseconds away? The reference position is Gaia DR3 5280724172322159872, RA 107.021803°, Dec −67.659779°.

### Comparison with the TESS pipeline

The [SPOC Data Validation report for sectors 1–96 (XML)](https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast%3ATESS%2Fproduct%2Ftess2018206190142-s0001-s0096-0000000300013489-01071_dvr.xml) records two relevant threshold crossing events (TCEs) for TIC 300013489. A TCE flags a signal for review. Its physical cause requires further evidence.

| Signal | Fitted period (days) | Difference-image centroid offset from target |
|---|---:|---:|
| TCE 1 · deeper dip | 5.2145156 ± 0.0000043 | 21.0 ± 2.5 arcsec |
| TCE 2 · shallower dip | 5.2145305 ± 0.0000161 | 20.9 ± 5.6 arcsec |

Both offsets point northeast toward TIC 300013485. The weak-secondary search for TCE 1 also peaks 2.6937 days after the primary (phase 0.5166). That search and TCE 2 use the same observations.

### Scope of a separate reduction

A separate Claude-assisted analysis of the same 39 TESS files reported a period of 5.2145211 days and secondary phase 0.5165. Its pixel fits favored TIC 300013485 in 25/25 primary and 18/22 secondary images, compared with 19/22 secondary images in the analysis below. This checks sensitivity to the reduction method. It did not repeat target screening, the phase randomization test or the orbital fits. The separate code is outside this repository.

![Folded blended light curves and aligned difference images with independent scales](results/signal.png)

**Top row.** Each color represents an observing interval. To see whether the pattern repeats, the plot overlays cycles using the initial period of 5.21453 days. Zero hours marks each predicted dip center. The vertical scales differ. The [event table](results/events.csv) gives mean deficits of **0.434%** and **0.081%** across the two sets of 2.5-hour windows. These percentages refer to the combined light in the aperture. Light from neighboring stars can dilute the apparent depth.

**Bottom row.** For each event, we estimated the usual brightness of each pixel from measurements before and after the dip, then subtracted the in-dip image. Yellow marks the largest loss of light. The white circle marks TIC 300013485 and the orange cross marks TIC 300013489. Compare the position of the bright patch across the two panels. Each panel has its own color scale.

## How the measurements were made

| Question | Data used | What to check |
|---|---|---|
| How deep are the dips? | [Ten-minute bins](results/events.csv), 132 primary and 130 secondary windows | Average `pdc_pct` separately for phase 0 and 0.517. |
| When do they occur? | [Two-minute samples](results/native_events.csv), 129 primary and 130 secondary windows | Stricter coverage around each event excluded three primary windows. The timing fit refines the period used in the figure. |
| Where does the light disappear? | [Pixel measurements](results/location.csv) from sectors 1, 4, 8, 27, 31 and 87, covering 25 primary and 22 secondary windows | Compare `485_16` with `489_16` in each row. The larger value indicates a stronger match at that position for a 16-arcsecond Gaussian width. |

Phase measures the fraction of a cycle since the primary dip. Phase 0.5 is halfway to the next primary. We used 0.517 to center the secondary windows. A separate [scan of trial phases](results/phase_scan.csv) peaked at 0.515. The [timing estimates](results/timing.csv) come from fitting the profiles within those windows. BTJD is the barycentric Julian date in TDB minus 2,457,000 days.

## Evidence and limits

- **Timing.** A fit to three observing intervals in 33 sectors gives 5.2145196 days and a primary epoch of BTJD 1326.34932. The central 95% range from 2,000 within-interval sector resamples is 5.2145114–5.2145284 days. Systematic uncertainties may extend beyond this range.
- **Secondary dip.** Estimated delays past phase 0.5 are 1.94, 2.01 and 2.12 hours. A phase scan found a flux deficit in 32 sectors at its maximum near phase 0.515. None of 10,000 independently shifted sector trials matched the peak. This conditional test omits the original target and period search.
- **Position.** Gaussian weights of width 16 arcseconds favor TIC 300013485 over TIC 300013489 for 25/25 primary and 19/22 secondary images. The secondary count falls to 17/22 for 21 arcseconds. These are related measurements. The interpolated peak positions do not establish an astrometric error radius.
- **Interpretation.** Two uniform disks on an eccentric orbit fit better than the circular case under the same depth constraint. The primary depth constraint (0.178 ± 0.020 in fractional flux) comes from these same data. Radius ratios are degenerate. The infrared comparison samples only 21 and 20 points near the two predicted centers and depends on window width.
- **Selection.** An exploratory screen began with 1,000 Sector 1 targets. After removing 21 planet host or TOI matches and 15 further binary matches, 964 remained. This package reproduces the selected target follow-up. It does not rerun that screen or the literature search.

Gaia DR3 5280724172322159872 has RUWE 9.32 and an image multi-peak fraction of 69%. These diagnostics warrant caution when interpreting a single-source position or brightness. They cannot establish a 5.21-day binary.

## Did the secondary dip deepen?

The [33-sector pixel analysis](pixel33/README.md) compares the same 129 primary and 129 secondary windows across extraction methods. We divided the mean secondary light loss by the mean primary light loss in each sector, then averaged these ratios over 25 earlier and eight later sectors.

| Measurement | 2018–21 | 2024–25 | 95% bootstrap interval for change |
|---|---:|---:|---:|
| Original TESS aperture | 0.161 | 0.290 | +0.045 to +0.211 |
| TIC 300013485 in a three-source fit | 0.233 | 0.214 | −0.066 to +0.029 |

**The apparent increase depends on how neighboring light is handled.** The secondary dip appears in both intervals, but the data do not establish that it deepened at TIC 300013485 itself. The three-source fit approximates the detector response, so a real change remains possible.

![Secondary profiles and changes in the secondary-to-primary ratio across extraction methods](pixel33/results/comparison.png)

The six-sector comparison above tests where the light was lost. The expanded analysis tests how much the loss changed over time. [Statistics](pixel33/results/summary.csv) · [Reproduction](pixel33/README.md#reproduction)

## How well can we distinguish the two positions?

[Testing the official TESS pixel response functions](prf33/README.md) showed no consistent improvement in secondary pixel predictions. None of the seven models established that the secondary dip deepened over time.

In an [injection and recovery test](injection/README.md), we added synthetic dips at either position in 1,026 off-eclipse windows and grouped repeated events into 264 sector and phase combinations. The Gaussian fit recovered all 264 groups per position at primary strength. At secondary strength it identified 245/264 (92.8%) at TIC 300013485 and 241/264 (91.3%) at TIC 300013489.

**These recovery fractions do not give the probability that TIC 300013485 is the source.** With a threshold for withholding ambiguous decisions calibrated on uninjected data, all three methods favored 485 in all 33 sectors at primary. At secondary, 13–22 sectors favored 485 depending on the method. The tracking model favored 489 in sector 5.

## Do deeper secondary dips appear closer to the primary?

[Combining all 33 sectors](depth_offset/results/stacked.csv) gives a separation of 3.10 arcseconds between the best-fitting primary and secondary positions. The signed east offset of the secondary relative to the primary was +5.38, +2.56 and −0.46 arcseconds in successive observing intervals. These image measurements do not establish physical motion.

![Signed east offset and separation versus secondary depth](depth_offset/results/depth_offset.png)

Deeper dips tended to have smaller east offsets. The association with total separation was weaker and its bootstrap range included zero. **The eastward association weakened substantially when depth and position came from separate events.** Errors shared by the two measurements could contribute to the trend. See the [split-event and injection tests](depth_offset/README.md).

## What would change this interpretation?

The strongest test would be to measure the two catalog positions separately during both dips. If only TIC 300013489 fades, the proposed source attribution would need revision. I particularly welcome independent reductions using a different pixel model and references that connect the earlier candidate to either position.

## Reproduce the follow-up

For the original analysis, use a clean directory with Python 3.9. The [33-sector extension](pixel33/README.md#reproduction) runs separately. The fetch step contacts MAST and IRSA and requires about 360 MiB of input storage.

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

### AI assistance

**Model label reported by the project author** — `6.3 Astra`

ChatGPT and Codex assisted extensively with data acquisition, coding, statistical analysis, literature searches, interpretation and writing. This independent work has not undergone peer review.
