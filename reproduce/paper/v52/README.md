# Shared Noise and Tuning in Empirical Bayes Wavelet Denoising

RAW and NOC use the same empirical Bayes baseline (EB0). RAW uses the energy
of the original neighborhood. NOC removes the target direction before measuring
that energy. A comparison at the RAW strength isolates the change in context.
Allowing NOC to select its own strength adds the effect of retuning. Table 4
also reverses the order of these changes.

## Rebuild the displays from saved results

Use a complete checkout of **nocurve**, including the [shared study summaries](../saved)
and [original pulse scans](../scans). Run from the repository root with a fresh
output directory. The scripts require R, digest, knitr and kableExtra. The
verified rendering environment used R 4.6.2, digest 0.6.39, knitr 1.51 and
kableExtra 1.4.0.

```sh
Rscript --vanilla reproduce/paper/v52/render.R check
Rscript --vanilla reproduce/paper/v52/render.R render results-v52
Rscript --vanilla reproduce/paper/v52/render.R verify results-v52
```

The first step checks the [input manifest](checksums.tsv), the relevant
[shared files](../checksums.tsv), function-level losses and paired contrasts,
Raman summaries and the terahertz reference. Rendering refuses to overwrite
an existing directory. Verification compares seven LaTeX tables and two
EPS figures with the [article checksums](expected.tsv). Line endings,
R graphics devices and package versions can affect byte-level comparisons.
Keep the checkout intact. A mismatch needs inspection before reuse.

| Article | Output | Interpretation |
|---|---|---|
| Table 1 | Typeset in the article | Definitions of EB0, RAW and NOC |
| Table 2 | `simulation.tex` | Whole-curve errors and peak preservation at 256 samples and noise SD 0.15 |
| Table 3 | `conditions.tex` | Strengths, fixed-strength savings and changes after retuning, by condition |
| Table 4 | `components.tex` | Changing context and strength in both orders |
| Table 5 | `bounds.tex` | Local risk estimates and leave-one-function-out ranges |
| Table 6 | `raman.tex` | Errors across 699 locations and features on common windows |
| Table 7 | `pulse.tex` | Errors against 48 held-out scans averaged at each delay |
| Table 8 | `calibration.tex` | Sensitivity to replacing global MAD by global Rice |
| Figure 1 | `figure_1_simulation.eps` | Four functions, with the mean of ten estimates per method |
| Figure 2 | `figure_2_applications.eps` | Raman row 1 and terahertz Scan003 with enlarged regions |

Two supporting files, `coverage.csv` and `pairs.csv`, summarize the
coefficient diagnostics and the exchange of strengths. The nine display
checksums cover the numbered numerical tables and figures only.

## Scope and units

**Simulation.** The [design](../design.tsv) crosses 40 oscillatory trains and
40 isolated peaks with three grid sizes, three noise levels and ten noise
replicates. All ten methods use the same 7,200 inputs. The 72,000 predictions
are summarized in [function means and contrasts](data/simulation).
Sampling uncertainty is across functions, with replicates averaged first.
Each function reappears at all nine settings. The 18 comparisons therefore
share information. The primary setting is G05.

The tables use the final assessment of the complete saved predictions.
Half-height crossings use local differences. [Rounding diagnostics](data/simulation/rounding.csv)
flag 85 method-window records in 26 windows. None enters the ten-method
common width set. At G05 all 400 isolated peaks contribute to height and
position, while 265 contribute to the common width comparison. An unresolved
width remains missing. Whole-curve losses retain those inputs.

**Raman.** The source is Cesar Alvarez-Llamas, Vincent Motto-Ros, Christophe
Dujardin, Jérémie Margueritat, David Rodney and David Martin-Calle,
[Raw Raman Spectra of a Heterogeneous Mineral Sample for High-Throughput
Noise2Noise Denoising, version 1](https://doi.org/10.5281/zenodo.18244161),
under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
In `train-data-5ms.h5`, use `raw_spectra`. Source locations are zero-based.
Rows 0, 88, 264, 440 and 616 were used in development and excluded.
Acquisition numbers are one-based. Blocks 1443–1458 and 1462–1477 locate
features. Acquisition 1481 supplies the sole input. Acquisitions 1482–1484
are unused. The channelwise mean of 1485–1500 gives the reference.

The [extract](data/raman) includes the 800 channels of row 1, the reference
mean and fitted values for plotting, plus per-location results and summaries.
The data were selected, averaged and reshaped as described above. Location
means give each of 699 locations equal weight. Of 1,081 candidate windows,
903 at 663 locations are shared in the primary ten-method comparison.
Locations without measurable peaks still contribute to whole-curve error.
The historical single-location data files elsewhere in the repository do
not enter this comparison.

**Terahertz.** The [source archive, version 1.0.2](https://doi.org/10.5281/zenodo.4876388)
contains the air scans in `dat/2017-03-20/Air Scans/Normal`. See the
[upstream MIT license](../scans/LICENSE). Scan003 supplies the input.
Scan004 was set aside. Scan005 through Scan052 give one reference, averaged
without alignment or rescaling. The example was chosen after inspecting the
original eight results. SG and WH were added later using only the input for
tuning. [Stored curves](data/pulse) are in volts. The plot shows millivolts,
and errors use microvolts or squared microvolts.

## Estimation and reporting

The original eight-method simulation used R 4.5.2 and mgcv 1.9-4. The
corresponding terahertz fits used R 4.6.0. Additional SG and WH fits and
the 699-location Raman study used R 4.6.2. Each method retained its own
tuning rule. In the [sensitivity analysis](data/sensitivity), EB0, RAW and
NOC use the global Rice scale and re-estimated priors. RAW and NOC reselect
their strengths. The seven external estimates stay fixed. No local scale
mixture enters the comparison.

The display commands run offline and do not fit models, select parameters
or generate data. The [package](../../../README.md) supplies the estimators.
The [original simulation scripts](../README.md) cover the earlier eight
methods. For inspection, [smoothers.R](methods/smoothers.R) contains the
quadratic Savitzky–Golay and second-difference Whittaker fits with input-only
GCV. Use `cils_plan(length(y), "SG")` or `cils_plan(length(y), "WH")` as the
second argument of `cils_fit(y, plan)`. [rice.R](methods/rice.R) gives
`rice_scale(y)`. [width.py](methods/width.py) gives the simulation half-height
measurement on a preselected, sign-oriented window of finite values.
These routines are separate from the renderer. The release reproduces
the article displays from saved outputs. It does not automate refitting
the entire ten-method study from raw data.
