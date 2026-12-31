# Manuscript A — Hold-out Amendment A4: pre-data design hardening

**Frozen date:** 2026-12-15  
**Status:** PRE-DATA. No confirmatory-year hourly weather series have been retrieved or inspected.  
**Supersedes for future hold-out execution:** A1 year set, A2/A2.1 mechanism-based Bridge-B authorization, and the iid-primary cross-year inference language in Statistical Plan v1.  
**Does not alter:** P0 development evidence, landscape protocol v2.1, tau grid, physical/economic model, decoder, solver hyperparameters, evaluation budget, seed IDs, or the predeclared directions derived from P0.

## A4.1 Why a further amendment is scientifically preferable

A pre-data adversarial audit identified two weaknesses in the prior confirmatory design.

1. **Year-set/inference coupling.** The 8-year set in A1 was enlarged from four years partly to make exact sign/Wilcoxon inference possible. That is a statistical convenience rather than the strongest deterministic sampling rule for meteorological generalization.
2. **Potential serial dependence.** Consecutive annual weather realizations at one site cannot automatically be treated as iid. Therefore exact Wilcoxon/sign-test p-values should not be the primary basis for a cross-year generalization claim.
3. **Outcome-conditioned Bridge B.** A2.1 would authorize the current NASA POWER product only if the 2008-current optimization analysis preserved the P0 scientific mechanisms. That is transparent, but it conditions source eligibility on scientific outcomes and is unnecessarily vulnerable to a selection-bias criticism.

Because no confirmatory-year weather outcome has been retrieved, these issues can be corrected without conditioning on hold-out results.

## A4.2 Revised deterministic confirmatory year set

NASA POWER's official Hourly API documentation states that hourly UTC/LST data are available from **2001-01-01** to near real time. The development year is 2008.

The confirmatory cohort is therefore the **maximal symmetric complete-calendar-year window around 2008 allowed by the start of the hourly archive**:

- before development: **2001, 2002, 2003, 2004, 2005, 2006, 2007**;
- after development: **2009, 2010, 2011, 2012, 2013, 2014, 2015**.

Thus `N_year = 14` and 2008 remains development-only.

This rule was fixed before retrieving any of these 14 hourly series. It is not based on landscape values, solver performance, or weather severity. It also avoids an arbitrary four-year truncation while retaining temporal symmetry about the development year.

Leap-year handling remains A3: remove exactly the 24 timestamps of 29 February from 2004 and 2012, with no interpolation; all primary years contain 8,760 hours. The primary wind source remains measured `WS50M`.

## A4.3 Revised source-version logic: source eligibility must not depend on reproducing the scientific effect

### Route A — same-pipeline interannual confirmation

Gate A remains unchanged in spirit. Retrieve current NASA POWER 2008 with the frozen request (same physical variables, coordinates, hourly UTC convention, unit transformations) and compare it to the frozen `hourly_2008.csv`.

If numerical equivalence is established under the predeclared exact/rounding-compatible rules, the 14-year cohort is classified as:

`same reconstructed NASA POWER weather pipeline — interannual confirmation`.

### Route B — current-product source-version replication

If Gate A fails numerically but the current service still provides the same declared physical variables (`WS50M`, `T2M`, `ALLSKY_SFC_SW_DWN`), coordinates, hourly UTC convention and documented units, **do not use P0 mechanism preservation as an authorization gate**.

Instead:

1. archive and quantify the 2008 frozen-vs-current input discrepancies;
2. run the frozen 2008-current structural/solver analysis as a **source-version bridge diagnostic**;
3. retain its results whether they support or contradict P0;
4. authorize the 14 current-product years on **source/data-integrity criteria only**, not on the direction of NF, FVC, GWO, GA, RANDOM, or target-mass results;
5. classify the cohort as:

`independent current-NASA-POWER source-version + interannual replication`.

Under Route B, the experiment no longer estimates a pure `omega_year` effect relative to the frozen 2008 artifact; it tests replication under a new source-product realization plus interannual variation. This limitation must be explicit.

### Route B stop conditions

Stop only for source/data-integrity reasons fixed independently of optimization outcomes, e.g.:
- requested variables no longer have the same physical meaning;
- UTC/timestamp semantics cannot be established;
- required hourly fields are unavailable or systematically missing;
- unit conversion cannot be documented;
- an undocumented transformation would be required to construct the P0 inputs.

A reversal of a P0 mechanism in 2008-current is **not** a source-integrity failure and must not be used to suppress the replication cohort.

## A4.4 Cross-year evidence and dependence

The **year remains the unit of meteorological generalization**. Thirty stochastic runs quantify within-year Monte Carlo variability and are never pooled as 14×30 independent cross-year observations.

Because annual weather effects may be serially dependent, the primary cross-year evidence is:

- all 14 year-level effects;
- median and IQR across years;
- number of years in the P0-predicted direction;
- separate summaries for 2001–2007 and 2009–2015;
- seven symmetric-distance pairs `(2007,2009), ..., (2001,2015)` as a temporal-symmetry sensitivity.

Classical iid exact Wilcoxon/sign-test p-values, if shown, are **sensitivity analyses only**, not the primary confirmation claim.

A dependence-aware resampling sensitivity may use a block bootstrap that preserves adjacent years within the pre-2008 and post-2008 segments. Block-length choices must be fixed before outcomes are inspected and sensitivity-reported. Methodological references: Künsch (1989), DOI `10.1214/aos/1176347265`; Politis & Romano (1994), DOI `10.1080/01621459.1994.10476870`.

## A4.5 Frozen scientific predictions remain unchanged

Structural contrast `.20 -> .10`:
- S1: `Delta NF_delta < 0`;
- S2: threshold-conditioned `Delta FVC < 0`.

Focused solver contrast, absolute median regret:
- A1 GWO: `Delta_r < 0`;
- A2 GA: `Delta_r > 0`;
- A3 RANDOM: `Delta_r > 0`.

Contradictory years are retained and reported. No metric, tau, algorithm, seed, budget or hyperparameter may be changed after confirmatory weather outcomes are retrieved.

## A4.6 Scope

Route A primarily tests interannual transfer of P0 relationships under the same reconstructed weather pipeline.
Route B tests a stronger but less isolated replication: source-version robustness plus interannual transfer.
Neither route establishes cross-formulation external validity; GeoH2/independent exact formulations remain a separate structural-triangulation layer.
