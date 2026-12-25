# nocurve

**Contextual empirical Bayes curve estimation**

The R package implements two contextual estimators, RAW and NOC.
Both update the odds of activity from a common empirical Bayes baseline
(EB0). RAW uses neighborhood energy directly. NOC first projects out
the target direction to remove the shared noise component.

## Shared Noise and Tuning in Empirical Bayes Wavelet Denoising

Can removing shared noise help when the two methods choose their own tuning
strengths? The [ten-method comparison](reproduce/paper/v52/README.md) examines
this question using 80 independent functions, 699 Raman locations and a
terahertz pulse. The primary comparisons use the global MAD noise scale
for EB0, RAW and NOC. The Rice estimate is a separate sensitivity analysis.

### Rebuild the article displays

From the repository root, use R with `digest`, `knitr` and `kableExtra`.
Choose a new output directory. These steps use the saved results and
require neither model fitting nor network access.

```sh
Rscript --vanilla reproduce/paper/v52/render.R check
Rscript --vanilla reproduce/paper/v52/render.R render results-v52
Rscript --vanilla reproduce/paper/v52/render.R verify results-v52
```

These commands rebuild Tables 2–8 and Figures 1–2, then compare their
checksums with the article files. Table 1 describes the estimators.
The [earlier eight-method study](reproduce/paper/README.md) retains
its original commands, numbering and single-location Raman example.

### Use the estimators

Install the [recorded dependencies](reproduce/dependency_pins.json) and run
`R CMD INSTALL .` from this checkout. See the [usage guide](vignettes/nocurve.Rmd)
and [estimator notes](vignettes/estimator.Rmd) for the API.

The [earlier four fixed curves](reproduce/development.md) remain available
as development examples. Their table numbers and simulation outputs belong
to the earlier draft.
