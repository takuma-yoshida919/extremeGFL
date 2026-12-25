# The scripts behind the paper

These reproduce every figure and table of

> Yoshida, T., Momoki, K. and Kawano, S. (2026).
> Structural grouping of extreme value models via graph fused lasso.
> arXiv:2602.15291.

| script | produces |
|---|---|
| `Section5.R` | `SimulationSection5()` — Figures 1 and 2 |
| `SectionS11.R`, `SectionS12.R`, `SectionS13.R` | Supplement S1.1–S1.3, SupFigure 1–6 |
| `SectionS13_threshold.R` | `SimulationSectionS13Threshold()` — the sensitivity to the threshold in Supplement S1.3, `SupFigure6_threshold.pdf` |
| `Section6.R` | `ApplicationSection6()` — the fit behind Section 6, and `app_final_<cutoff>.rds` |
| `SectionS2.R` | `SupplementSection2()` — Supplement S2, SupFigure 7–13 and the cut-off table |
| `app_final_figures.R` | Figures 4 and 5, Table 1 |
| `app_common.R`, `JapanMaps.R` | shared setup and the map drawing |

Run them from a writable working directory; each writes its output there.

```r
setwd("somewhere/writable")
file.copy(dir(system.file("paper", package = "extremeGFL"), full.names = TRUE), ".")
source("Section5.R")
SimulationSection5(n = 120, Monte = 1000, SEED = 1, rho = 0.9, cores = 22)
```

`Monte = 1000` on 22 cores is the run reported in the paper and takes hours.
`Monte` must be at least 2: the figure code aggregates over the third dimension
of the result array, which collapses at `Monte = 1`.

## The application needs data that is not shipped here

`Section6.R`, `SectionS2.R` and `app_*.R` expect these in the working directory.
Redistribution rights for the originals have not been established, so the
package ships code only.

| file | contents |
|---|---|
| `dataset.csv` | `n × J` daily precipitation, one column per site, `NA` where missing |
| `location.csv` | one row per site, with columns `latitude` and `longitude` |
| `TailDep.csv` | one row per pair: site `i`, site `j`, tail dependence coefficient |
| `JPN_adm0.shp` | a polygon of Japan, for the maps only |

The paper uses daily precipitation at 996 Japanese sites over 3519 wet-season
days, with the tail dependence coefficients computed by `extRemes::taildep`.
The simulation scripts need none of this and run as they are.

## How these differ from the authors' working copies

Only the preamble. In the working folder each script loaded the estimator with
`source("extremeGFL.R")` and `sourceCpp(...)`; here that is `library(extremeGFL)`.
Two consequences worth knowing:

* the comment in `Section5.R` and `SectionS11-13.R` about each parallel worker
  needing its own build directory no longer applies — the workers load a
  compiled package — though the code that sets `TMPDIR` is harmless and was
  left in place;
* `Section6.R` and `app_common.R` no longer resolve `../Simulation`, and set
  only `APP`, the directory the data files are read from.

Everything else is byte-identical to the authors' copies, so the two can be
diffed.
