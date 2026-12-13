# nocurve

**Contextual empirical Bayes curve estimation**

The R package implements NOC, the proposed noise-orthogonal contextual estimator.
EB0 supplies the common empirical Bayes baseline. RAW uses unprojected
neighborhoods and provides the matched comparison for assessing projection.

This repository contains the R package and code for the manuscript's four
simulation scenarios and the single Raman training–test split.

## Installation and manuscript runs

Use R 4.5.2 for the simulation or R 4.6.0 for the Raman application. A C++17
toolchain and Python 3 are needed. Run the commands from the repository root.
The [dependency record](reproduce/dependency_pins.json) gives exact R package
versions. Install the pinned dependencies in an R library for the reproduction,
then install `nocurve` from this checkout:

```sh
R CMD INSTALL .
Rscript --vanilla reproduce/run.R simulation results-simulation
Rscript --vanilla reproduce/run.R raman results-raman
```

The simulation generates 100 independent noise draws per scenario using the
recorded seed rule and fits all eight methods to each input. It writes fitted
values, tuning parameters and original-grid loss summaries, including Monte
Carlo standard errors. The Raman script fits all eight methods to the training
spectrum and then reads the test reference to calculate RMSE, MAE and MAXAE.
Each command takes a new output directory.

The manuscript's simulation tables use the complete validated run on x86-64
Linux with R 4.5.2 and mgcv 1.9-4. This run covers 400 data sets and 3,200
method fits. For numerical comparisons with those tables, use the original
platform and the pinned dependency versions. Native REML fits can show
small numerical differences across platforms.

The [simulation design](reproduce/data/simulation.json) records the four mean
functions. The [Raman data note](reproduce/data/ATTRIBUTION.md) documents the
single split and attribution.

## Reproduce Table 5 and Section 4.6

Run the following command from the repository root with R and `digest`.
It reads the archived diagnostics for the 400 simulated inputs.
No model fitting, tuning or random draws are required.

```sh
Rscript --vanilla reproduce/diagnostics.R summary diagnostics-summary
```

The script checks the input hashes and study keys. It writes the LaTeX
body of Table 5, paired estimates and Monte Carlo standard errors
(`paired_contrasts.tsv`), selected strengths by scenario (`strengths.tsv`)
and the denominators and counts in Section 4.6 (`section46_design.tsv`
and `section46_counts.tsv`). Each command requires a new output directory.

To reconstruct these diagnostics from the saved observations, priors and
strengths, install the pinned dependencies and `nocurve` from this checkout.
The optional command below also checks each reconstructed record against
the archived values. It uses the saved simulation inputs regardless of
the output directory chosen for a separate simulation run.

```sh
Rscript --vanilla reproduce/diagnostics.R replay diagnostics-replay
```

### Reading the archived records

The [diagnostic files](reproduce/data/diagnostics) come from the same
four scenarios and 100 realizations per scenario as Tables 3 and 4.

* `inputs.rds` contains the grid, four mean curves and the observations,
  fitted noise scales, level priors and two strengths for each simulated input.
* `losses.tsv` pairs NOC (N) and RAW (R) at the NOC strength `a` and the
  RAW strength `b`. For example, `Nb` uses projected context at the RAW
  strength. Each loss is 1,000 times the sum of squared errors divided by
  256. The nine pulse sites in C4 and the remaining 247 sites contribute
  to that same total. Table 5 averages both orders of changing context and
  strength. A negative total favors NOC.
* `geometry.tsv` records the raw and projected ranks at each detail row.
  The `away` flag indicates that the target and its neighbors have no
  support on the pulse. `levels.tsv` reports counts by input and level
  for the 1,606 eligible fits with a spike and one active scale.

The curve comparison uses the fitted noise scale. The conditional check
uses the generating scale 0.15 and evaluates both rules at each common
strength. The sufficient condition holds by this check for 3,917 of
780,128 eligible rows. Rows overlap, and failure to certify a row leaves
its status unresolved. These counts describe the scope of the bound.

## Render the manuscript displays

From the repository root, pass two directories of completed results and a new
output directory. Rendering uses base R graphics, knitr (checked with 1.51)
and kableExtra (checked with 1.4.0).

```sh
Rscript --vanilla reproduce/render.R results-simulation results-raman manuscript-displays
```

The simulation directory supplies `scenario_metrics.tsv`,
`balanced_metrics.tsv` and `mean_curves.tsv` for the complete
100-replication study. The Raman directory supplies `predictions.csv` and
`test_errors.csv` for the fixed training–test split. Use the corresponding
directories from a completed run or the archived results used for the paper,
which can be requested from the corresponding author. The renderer reads
these files directly and checks the Raman scores against the saved predictions.

| Manuscript display | File |
| --- | --- |
| Table 3. Losses by simulation scenario | `scenario_losses.tex` |
| Table 4. Losses averaged equally over scenarios | `overall_losses.tex` |
| Table 5. Projection and strength contributions | `table5.tex` from `diagnostics.R` |
| Table 6. Raman test errors | `raman_case_metrics.tex` |
| Figure 1. Mean estimated simulation curves | `simulation_mean_curves.eps` |
| Figure 2. Estimated Raman spectra | `raman_case.eps` |

The two descriptive tables are defined in the manuscript's LaTeX source.
For a PDF-based LaTeX workflow, convert the EPS outputs with `epstopdf`, for example
`epstopdf manuscript-displays/simulation_mean_curves.eps`.
