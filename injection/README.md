# Which position did the injected signal come from?

[한국어 분석](README.ko.md) · [Recovery statistics](results/summary.csv) · [Observed decisions](results/actual.csv)

We tested identification between two known positions at known times. We injected a moving TESS response into 1,026 disjoint windows in real observations, all more than four hours from predicted eclipse centers. Grouping two to six repetitions at the same phase in a sector produced 264 groups. Each scenario reuses the same noise. The table uses the Gaussian fit with no margin threshold.

| Mean loss within ±1.25 hours | Correct at 485 | Correct at 489 |
|---|---:|---:|
| 6.2 electrons/s | 264/264 | 264/264 |
| 1.4 electrons/s | 245/264 | 241/264 |
| 0.7 electrons/s | 192/264 | 202/264 |

At secondary strength the individual event rates were 85.0% and 77.1%. Group recovery intervals from 10,000 sector resamples were 89.4–95.8% and 87.5–94.7%. The test assumes a single varying source. The experiment uses a known period and does not test blind period recovery.

![Left, simulated recovery by strength. Right, real secondary decisions for 485, undecided and 489](results/recovery.png)

## Withholding weak decisions

The score is the residual sum of squares for 489 minus that for 485 after fitting a nonnegative amplitude and background plane at each location. Without injections the Gaussian method chose a position in 263/264 groups. We therefore also require the absolute score to exceed the 95th percentile of uninjected groups outside the sector being tested. This exploratory rule left 250/264 control groups undecided. At secondary strength the Gaussian method made 159 correct decisions, one error and 104 abstentions for 485. For 489 the counts were 152, five and 107.

| Actual secondary dips | Favor 485 | Undecided | Favor 489 |
|---|---:|---:|---:|
| Gaussian | 22 | 11 | 0 |
| PRF | 19 | 14 | 0 |
| Aligned and tracked PRF | 13 | 19 | 1 |

All methods favored 485 in all 33 primary sectors. These tests share observations and some calibration inputs. The injection model uses a trapezoid and measured pointing drift. Additional scenarios shift the position or broaden the profile. We keep the real noise without simulating extra photon noise. The timing of the dips is assumed known. See the [project disclosure](../README.md#ai-assistance).

## Reproduction

From the repository root with [dependencies](../requirements.txt) and curl installed, run the following commands. The 66 FITS products from the [33-sector study](../pixel33/README.md) are reused. Both fetch commands support `--offline` when all inputs are available.

```sh
python pixel33/fetch.py
python prf33/get_models.py
python prf33/experiment.py
python prf33/compare.py
python injection/inject.py
python injection/evaluate.py
python injection/check.py
```

The final check compares seven generated tables in `output/prf33/` and `output/injection/` to the snapshots byte for byte. Numerical libraries can affect the last digits. In [summary.csv](results/summary.csv), series means grouped events, forced withholds ties only, and screened applies the control threshold. For null data correct_pct measures abstentions.
