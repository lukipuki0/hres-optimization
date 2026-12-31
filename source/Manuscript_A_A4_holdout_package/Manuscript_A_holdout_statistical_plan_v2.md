# Manuscript A — Confirmatory interannual statistical plan v2

**Date frozen:** 2026-12-15  
**Status:** PRE-DATA  
**Governing amendment:** A4

## 1. Cohort and unit of evidence

Development year: 2008.
Confirmatory years: 2001–2007 and 2009–2015 (`N=14`).

Year is the unit of meteorological generalization. The 30 stochastic replicates per algorithm/tau/year quantify within-year Monte Carlo variability only.

## 2. Structural endpoints

For each year y:
- `Delta_NF(y) = NF_delta(tau=.10) - NF_delta(tau=.20)`; P0 prediction < 0.
- `Delta_FVC(y) = FVC_tau=.10 - FVC_tau=.20`; P0 prediction < 0.

Report all 14 values, median/IQR, sign count, pre/post strata, and the seven equidistant-year-pair summaries.

## 3. Solver endpoint

Primary within-year endpoint:
`r = f_best,B - f*_discretized` with `B=600`.

For A in {GWO, GA, RANDOM} and year y:
`Delta_r(A,y) = median_run r(A,y,tau=.10) - median_run r(A,y,tau=.20)`.

Frozen directions:
- GWO < 0;
- GA > 0;
- RANDOM > 0.

The absolute-regret endpoint remains primary because it avoids a moving percentage denominator when tau changes.

## 4. Primary cross-year interpretation

Primary evidence is replication/effect-size based rather than an iid-null-hypothesis test:
- individual year-level effects;
- median and IQR;
- direction count;
- pre-2008 and post-2008 summaries;
- symmetric-distance-pair sensitivity.

A generalization claim must be phrased in terms of persistence/replication across the fixed meteorological cohort, not universal probability over all possible climate years.

## 5. Dependence-aware uncertainty sensitivity

If interval estimation is desired, use a segment-preserving block-resampling sensitivity:
- preserve the two ordered segments 2001–2007 and 2009–2015;
- do not create blocks crossing the missing development year 2008;
- primary block length 2 years;
- sensitivity block length 3 years;
- 10,000 bootstrap replicates;
- report percentile 95% intervals for the median year-level effect.

These intervals are sensitivity evidence because N=14 is still modest. They are not represented as asymptotic guarantees.

References:
- Künsch, H.R. (1989), *The Jackknife and the Bootstrap for General Stationary Observations*, DOI `10.1214/aos/1176347265`.
- Politis, D.N. & Romano, J.P. (1994), *The Stationary Bootstrap*, DOI `10.1080/01621459.1994.10476870`.

## 6. Classical iid tests are secondary only

Exact/tie-correct Wilcoxon signed-rank and exact sign tests may be reported as sensitivity analyses, with Holm adjustment separately for:
- structural family {S1,S2};
- solver family {GWO,GA,RANDOM}.

Their p-values are explicitly labelled as relying on an iid/exchangeability approximation that may be imperfect for adjacent meteorological years. They cannot override the year-level replication pattern.

## 7. Secondary solver response

Within each year/tau/algorithm report success <=0.5% and <=1% relative to that year/tau discretized optimum, with Wilson intervals across 30 stochastic runs. Cross-year success summaries remain secondary because the target moves with each year's optimum.

## 8. No exclusions by scientific outcome

A confirmatory year is excluded only for predeclared source/data-integrity failure. A year that contradicts P0 remains in every analysis.

## 9. Route A vs Route B reporting

- Route A: same-pipeline interannual confirmation.
- Route B: source-version + interannual replication.

The two labels are never conflated in the manuscript.
