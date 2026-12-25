# Earlier eight-method study

For *Shared Noise and Tuning in Empirical Bayes Wavelet Denoising*, use the
[current ten-method comparison](v52/README.md). The commands and table
numbers below refer to the earlier manuscript with a single Raman location.

## Contextual Empirical Bayes Wavelet Shrinkage

## Read the comparison

EB0 fits the levelwise prior. RAW and NOC keep its active amplitude distribution and adjust the odds of activity using raw and projected neighborhood energy, respectively. Both select one strength from the input. The paired comparison first changes context at the RAW strength and then changes strength along the NOC path.

The independent-function experiment supplies Section 4. The [original fixed curves](../development.md) were used during development. They do not enter these estimates.

## Rebuild the displays from the saved results

Run from the repository root with R, `digest`, `knitr` and `kableExtra`. Choose a new directory. Neither command fits models, draws observations, installs packages or accesses the network.

```sh
Rscript --vanilla reproduce/paper/study.R check
Rscript --vanilla reproduce/paper/render.R results-displays
```

The first command checks the 7,200-row design and [file manifest](checksums.tsv). The second verifies the same input files, reads the [archived estimates](saved), checks both application references and produces the following displays. Tables 1 and 2 describe the methods in the article.

| Article | File | Reading the output |
|---|---|---|
| Table 3 | `losses.tex` | Losses and paired differences at G05 |
| Table 4 | `conditions.tex` | Mean strengths, savings, costs and differences in all 18 cells |
| Table 5 | `components.tex` | Both orders of changing context and strength, with the between-family contrast |
| Table 6 | `bounds.tex` | Local risk estimates and leave-one-function-out ranges |
| Table 7 | `raman_case_metrics.tex` | Four errors against the mean of 16 Raman acquisitions |
| Table 8 | `pulse.tex` | Four errors against the mean of 48 later terahertz scans |
| Figure 1 | `figure_1_simulation.eps` | Mean curves for four examples and paired regional MSE differences for both families |
| Figure 2 | `figure_2_applications.eps` | Raman spectrum and terahertz pulse with enlarged views of the fitted curves |

In **Figure 1(a)**, each colored curve averages ten separately tuned estimates of one function. Gray shows the true curve. **Figure 1(b)** uses all 40 functions in each family at G05. Each bar extends two paired Monte Carlo standard errors on each side of the mean. Negative differences favor NOC. Both regional contributions use the full grid size as the denominator. The difference compares the separately tuned estimators.

In **Figure 2**, gray shows the measured input. The insets show the eight estimates at the original sample locations. Panel (a) enlarges the first Raman peak. Panel (b) shows the full terahertz pulse in millivolts. The left inset shows four delays around the main peak at 5.70 ps, where RAW and NOC nearly coincide. The right inset shows nine delays spanning two troughs between 6.30 and 6.71 ps. The held-out averages are the references for Tables 7 and 8 and are omitted from the plots.

Tables 7 and 8 report MSE, RMSE, MAE and MAXAE in the same method order. Bold values identify column minima before rounding. The Raman errors use intensity units and the terahertz errors use microvolts, with squared units for MSE.

The [figure code](lib/figures.R) uses one legend per figure, black serif labels and a consistent color and line pattern for each estimator. Include both EPS files at full width without cropping. The article artwork was rendered with R 4.6.2. Device headers and typography can vary across R versions. The LaTeX table bodies use booktabs and multirow.

For optional 300 dpi PNG previews, run the following from the repository root after rendering the EPS files. This requires Ghostscript (`gs`) and a new preview directory.

```sh
(
  set -eu
  mkdir results-displays/previews
  for name in figure_1_simulation figure_2_applications
  do
    gs -q -dSAFER -dBATCH -dNOPAUSE -dTextAlphaBits=4 -dGraphicsAlphaBits=4 \
      -dEPSCrop -r300 -sDEVICE=png16m \
      -sOutputFile="results-displays/previews/$name.png" "results-displays/$name.eps"
  done
)
```

### Evidence behind the comparison

* `cells.tsv` holds each loss and contrast with its function-level Monte Carlo standard error. At the RAW strength, G is the saving from projection. P is the signed cost of reselecting strength on the projected path. W = P − G is NOC minus RAW. Negative W favors NOC. G, P and W use 1,000 times MSE. The MSE, MAE and MAXAE columns of the original loss records use unscaled units.
* `support.tsv` divides both regional sums by the entire grid size. `bias_variance.tsv` includes the correction for averaging ten replicates. `tuning_summary.tsv` gives the distributions of a (NOC) and b (RAW). `family_comparison.tsv` contrasts independent function laws. `condition_comparison.tsv` uses the same functions across settings.
* Section 4.7 uses consecutive pairs at G05. The odd replicate supplies the fitted prior and strength. The even replicate supplies the coordinates. This conditional diagnostic uses the true scale and the opposite sign, RAW minus NOC. `coverage.csv` totals the nested row counts in `pairs.tsv`. Eligibility can differ by function. `pair_functions.tsv` retains missing values when no pair is eligible.
* For Section 4.8, `local_bounds.tsv` and `influence.tsv` report plug-in estimates and deletions. The radius is 0.2 times the noise standard deviation. A negative estimate carries sampling uncertainty. These values are not confidence limits.
* Section 4.9 exchanges RAW strengths along each pair's projected paths. `pairs.csv` reports the function-level means and standard errors of the conditional and exchange diagnostics. The raw paths, 20-point quadrature check, endpoint closure and moment computations are in [pairs.R](lib/pairs.R) and [risk.R](lib/risk.R). Regenerating them requires the fitted paths from the full experiment.
* `dispersion.txt` checks the within-reference term in Equation (50). The pulse CSVs give losses and signed errors in volts or squared volts before the table converts them to microvolt units. `pulse_checks.txt` includes the half-reference comparison and the largest error's contribution.

## Generate new copies of the fits

These commands describe a **separate, computationally intensive reproduction**. The saved-results route above is sufficient for the displays. Use the package installed from this checkout, the [27 pinned dependencies](../dependency_pins.json), Python 3 with assertions enabled, and a C++17 toolchain. Install dependencies first. Keep one R library per environment. A different numerical platform can affect REML and individual fitted values. The portable implementation runs sequentially, so the original parallel runtime does not apply.

### Simulation

The original study used R 4.5.2 on x86-64 Linux. Start in the repository root. The input stage creates a new directory. The fitting stage accepts that directory and resumes checked batches. Run a single writer. The evaluation stage reads the saved estimates and reference curves after fitting is complete.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export BLIS_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export R_ENABLE_JIT=0 PYTHONOPTIMIZE=0
R CMD INSTALL .
Rscript --vanilla reproduce/paper/study.R generate results-study
Rscript --vanilla reproduce/paper/study.R fit results-study
Rscript --vanilla reproduce/paper/study.R evaluate results-study
```

The [generator](lib/design.R) uses R's Mersenne–Twister, Inversion and Rejection settings. Number trains h = 1,…,40 and isolated peaks h = 41,…,80. The shape seed is 2034000000 + h. Draw uniforms for amplitude, length and position, then frequency and two phases for O or asymmetry and sign for P. The integer frequency is 4 + floor(4U). The peak sign is negative when its uniform is below 0.5. Within each law the [settings](design.tsv) run in order of increasing grid size (128, 256, 512) and then increasing noise SD (0.075, 0.15, 0.30). Replicate r of setting g uses seed 2034100000 + 90(h − 1) + 10(g − 1) + r and n standard normal draws in grid order. The central setting is G05.

The fit phase receives observations alone. It checks six method groups per input, including the joint EB0, RAW and NOC calculation, and saves ten batches of 4,320 groups. A failed check stops the run. Repeat the same fit command to verify completed batches and restart the incomplete batch. For 512 points the engine increases only the input-size guards in temporary copies of the spline precision helpers. K stays at 96. The coefficient limit is 1e−8. The outer Hessian flag is diagnostic. The evaluation verifies counts, paired losses, the exchange calculation and the numerical bounds. It writes the summaries to `results-study/report`. Each function contributes ten noise replicates per setting. The standard errors use 40 independent functions per law.

### Applications

The original applications used R 4.6.0. Install the package and pinned dependencies in that R environment. Both commands expect new directories. No observations from either reference enter tuning.

```sh
export R_ENABLE_JIT=0 PYTHONOPTIMIZE=0
R CMD INSTALL .
Rscript --vanilla reproduce/run.R raman results-raman
Rscript --vanilla reproduce/paper/pulse.R results-pulse
Rscript --vanilla reproduce/paper/render.R results-rebuilt results-study/report results-raman results-pulse
```

* **Raman.** [Source, authors and CC BY 4.0 attribution](../data/ATTRIBUTION.md). The selected location is zero-based row 440. Acquisition 1481 is the only input. Acquisitions 1482–1484 are unused. The mean of 1485–1500 is the test reference. The individual spectra also permit checking its dispersion. The location was selected after inspecting development results.
* **Terahertz.** [Mohtashemi et al.](https://pubmed.ncbi.nlm.nih.gov/33726037/) and [Dodge et al., archived release 1.0.2](https://zenodo.org/records/4876388). The [source directory](https://github.com/dodge-research-group/thz-tds-mle/tree/v1.0.2/dat/2017-03-20/Air%20Scans/Normal) supplies the [49 unmodified scans](scans) under the [upstream MIT notice](scans/LICENSE). Scan003 is the sole training scan. Scan004 was inspected during screening and is excluded here. The eight fits were fixed before opening Scan005–Scan052. The renderer averages those 48 voltages at each of 267 delays with no alignment or rescaling. Inclusion in the article followed outcome review. The 48 later scans yield one reference in a single session.

The saved-output checks cover the reported values and the display code. The portable full study and application refits were not rerun for this revision.
