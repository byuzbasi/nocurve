# nocurve

**Contextual empirical Bayes curve estimation**

The R package implements NOC, the proposed noise-orthogonal contextual estimator.
EB0 supplies the common empirical Bayes baseline. RAW uses unprojected
neighborhoods and provides the matched comparison for assessing projection.

## When Does Removing Shared Noise Improve Empirical Bayes Wavelet Shrinkage?

The [paper guide](reproduce/paper/README.md) covers the independent-function
study, a Raman spectrum and a terahertz pulse. The comparison asks what
projection changes at a common strength and what happens after reselection.
The function is the sampling unit for Monte Carlo uncertainty.

### Inspect the results without fitting

From the repository root, use R with **digest**, **knitr** and **kableExtra**.
Choose a new output directory. No package installation, data download or
simulation takes place in these two commands.

```sh
Rscript --vanilla reproduce/paper/study.R check
Rscript --vanilla reproduce/paper/render.R results-displays
```

This produces the six numerical tables (3–8) and all three EPS figures.
Tables 1 and 2 describe methods. They are typeset directly in the article.

### Use the estimator

Install the [recorded dependencies](reproduce/dependency_pins.json) and run
`R CMD INSTALL .` from this checkout. See the [usage guide](vignettes/nocurve.Rmd)
and [estimator notes](vignettes/estimator.Rmd) for the API.

The [earlier four fixed curves](reproduce/development.md) remain available
as development examples. Their table numbers and simulation outputs belong
to the earlier draft.
