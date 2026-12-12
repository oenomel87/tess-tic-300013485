# Do official TESS response functions improve the fit?

[한국어 분석](README.ko.md) · [Reproduction](../injection/README.md#reproduction) · [Results](results/summary.csv)

We compared seven ways to predict a held-out pixel in the same 129 primary and 129 secondary difference images. Each event uses a 7×7 patch. Each fit includes three sources and a background plane. A leave-one-pixel-out calculation measures prediction error, with equal weight per sector. The true flux of each star remains unknown.

[MAST documentation](https://outerspace.stsci.edu/spaces/TESS/pages/14563420/2.0%2B-%2BData%2BProduct%2BOverview) describes the two PRF releases used here. We interpolated [55 reference grids](models.tsv) across detector and subpixel positions. The alignment model uses off-eclipse images and eight [Gaia DR3 field positions](field.csv). Tracking uses pointing offsets during each event. Motion correction estimates pixel changes from pairs of off-eclipse exposures.

The best primary result among the tested methods reduced prediction RMSE by 2.39% (sector bootstrap interval −0.27% to +4.99%). That combination of PRF and motion correction increased secondary RMSE by 0.81%. We found no consistent improvement for the secondary. None of the seven secondary-to-primary ratio changes excluded zero at the central 95% bootstrap level.

![Positive values indicate lower prediction errors for primary (left) and secondary (right) dips](results/prediction.png)

A separate single-source comparison favored TIC 300013485 for all 33 primary sectors and 28–30 secondary sectors, including small differences. The [injection test](../injection/README.md) examines what happens when we withhold close calls. See the [AI disclosure](../README.md#ai-assistance).
