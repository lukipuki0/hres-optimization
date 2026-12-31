# Manuscript A — Authoritative characterization protocol v2.2
Date frozen: 2026-12-15
Role: authoritative internal protocol incorporating pre-data Amendment A4; supersedes v2.1 hold-out execution rules while preserving all P0 definitions/results.

## 0. Epistemic status
P0 (Luciano/Li-derived HRES-H2 family) is the DEVELOPMENT/CALIBRATION benchmark. It was used to discover, reject, refine and stabilize descriptors. P0 findings are not to be presented as preregistered confirmatory hypotheses.

External models selected only AFTER this v2 freeze constitute the confirmatory stage. No external model may be modified post hoc to reproduce a P0 pattern.

## 1. Optimization-instance object
Represent a problem instance as

P(theta,tau,R,omega) = (X_R, f_{theta,R,omega}, g_{theta,R,omega}, tau),

with feasible set F={x in X_R : g(x)<=tau} for the current single search-visible outer constraint in P0.

- theta: physical/operational parameters inside evaluator/dispatch.
- tau: explicit threshold of a search-visible constraint.
- R: representation, discretization, hierarchy/canonicalization.
- omega: exogenous site/year/resources/demand/cost data.

Landscape descriptors are never reported without protocol Pi:
L_profile(P;Pi).
Solver response is separate:
R_solver(P,A,B).

No scalar hardness index is defined.

## 2. Reference domain and measure
### 2.1 Primary P0 sampled domain
S_m(P) = {W_j=j*C_tot/(m-1), j=0,...,m-1} x C_eff.
Primary m=41. Resolution audit m=21. Finer grids are used only for explicitly declared tail/validation tasks.

C_eff contains unique physical catalog designs after canonicalization. If battery power B_P=0, duration is canonicalized to 0 so duplicate physical zero-battery encodings do not receive extra mass.

### 2.2 Problem-centric reference measure
mu_can is uniform counting measure over S_m. This is a STUDY-DEFINED neutral design measure, not claimed as uniquely canonical in mathematics.

### 2.3 Algorithm-induced measure
When predicting a specific algorithm, use its actual proposal/decoder-induced measure mu_A. In particular, Random Search validation uses mu_RANDOM rather than mu_can.

Measure-sensitivity audit for FR: canonical vs decoder-induced measures preserve the full 8-instance ranking (Spearman=1.0) and all AGSR tightening directions; maximum absolute FR difference ~0.0253. Therefore mu_can remains the primary problem-centric reference measure.

## 3. Shared structural movement kernel K_delta
RFBC and AC1 MUST use the same transition mechanism.

State = (W-grid index, effective catalog).
At each transition choose uniformly one of four design coordinates:
1. W
2. electrolyzer module count n_E
3. battery power B_P
4. battery duration h_B

Movement:
- W: +/- delta_W times full physical W range, mapped to exact grid displacement when represented; boundary clipping creates self-loop where applicable.
- n_E: one adjacent catalog level +/-1 when available.
- B_P: one adjacent catalog level, with explicit canonical transition from B=0 to admissible active-duration states and canonical return to B=0.
- h_B: one adjacent admissible duration only when battery active.
- no valid move -> self-loop.

Primary delta_W=5% of physical W range.
Sensitivity: 2.5%, 5%, 10%.
Random walks: 100 walks x 500 states/transitions.
RFBC frozen seed: 20261215 unless seed sensitivity explicitly reported.
AC1: seeds 20261215, 20261216, 20261217; report mean and seed SD.

## 4. D1 — Feasibility / constraint structure
### 4.1 Feasible Ratio (FR)
FR = mu_can(F).
Literature-standard concept. Interpretation: global feasible mass under declared measure. NOT a universal hardness metric.

P0 exhaustive enumeration calibrates 41W FR approximation; mean absolute error ~0.328 percentage points, max ~0.660 pp across I1-I8.

### 4.2 Structural Neighborhood Feasibility (NF_delta)
PRIMARY structural local-feasibility descriptor. FN10 remains a relevant sample-based companion/robustness descriptor; it is not replaced conceptually, but it is not treated as density-invariant.

For feasible x, let N_delta(x) be the explicit one-coordinate structural neighbor set defined by the representation, with W +/- delta_W and one-step discrete moves. Then

NF_delta = E_{x~mu_can(.|F)} [ |N_delta(x) intersect F| / |N_delta(x)| ].

This is a STUDY-DEFINED operationalization inspired by neighborhood-feasibility literature; do not claim it reproduces a literature formula exactly.

Primary delta=5%; sensitivity 2.5/5/10%.
21W vs41W rank Spearman=1.0 and max absolute change ~0.00224 in P0.

Critical wording: high NF_delta means feasible designs tend to have feasible one-coordinate structural neighbours under this representation. It does NOT prove global topological connectedness.

FN10 k-nearest sampled metric is retained as a relevant sample-based local-feasibility descriptor and robustness check. Its sample-density dependence must be reported explicitly; NF_delta provides a representation-defined structural counterpart whose neighbourhood is not determined by k-nearest sample density; it remains representation- and resolution-dependent and therefore requires the stated sensitivity audits.

### 4.3 Ratio of Feasible Boundary Crossings (RFBC)
RFBC = fraction of K_delta random-walk transitions whose feasibility status changes.
Formula follows constrained-landscape literature; transition kernel is study-defined/frozen.
Interpretation: boundary exposure under Pi, NOT severity itself.

## 5. D2 — Objective / quality structure
### 5.1 Objective autocorrelation AC1
AC1 = mean lag-1 Pearson autocorrelation of objective values along K_delta walks, objective evaluated irrespective of C5 feasibility.

This is the PRIMARY intrinsic objective-smoothness support descriptor.
Primary 41W, 5% values under unified kernel:
- I1/I2/I8 = 0.9636365
- I3 = 0.9474199
- I4/I7 = 0.9741303
- I5/I6 = 0.9312146

21W vs41W differences <=8.5e-5 for unique objective families; 2.5/5/10% step-size rank ordering invariant. Older AC1 values from a 50/50 W-vs-pooled-catalog kernel are superseded.

Allowed wording: locally highly autocorrelated/smooth under tested structural kernels. Prohibited: globally unimodal, convex, easy.

### 5.2 Relative near-optimal concentration Q_epsilon
For discretized known optimum f*:
Q_eps = mu_can({x in F : (f(x)-f*)/f* <= eps}) / mu_can(F).

Study-defined conditional CDF descriptor, not a standard hardness metric.
Present sensitivity panel eps={2%,5%,10%}. Use 1% only for operational Random validation.

CRITICAL: cross-threshold comparisons are not absolute-quality comparisons because f*(tau) moves. For tau-family causal interpretation use a common absolute cutoff c:
M_tau(c)=mu({x:g(x)<=tau, f(x)<=c}).

### 5.3 Target mass U_epsilon
U_eps = FR * Q_eps under the same measure.
Derived quantity, not independent dimension.
For Random validation use U_eps under mu_RANDOM, not mu_can.

### 5.4 Feasible-region objective-distance association (FDA_F)
FDA_F = Spearman rho(f(x), d(x,x*) | x feasible).
Primary d: min-max-normalized physical L1 on phi(x)=(W,E,B_P,B_E), B_E=B_P*h_B.
Sensitivity: normalized L2 and Pearson-vs-Spearman.
Study-defined constrained adaptation inspired by classical FDC; do not call it canonical FDC and do not infer causality from it.

## 6. D3 — Objective-constraint interaction
### 6.1 Raw objective-constraint association
rho(f,g) under fixed measure/sample describes intrinsic association between objective and the unthresholded constraint output. It is invariant when only tau changes.
For 200MW P0 family rho_s(f,AGSR) ~ -0.760637 for every tau.

### 6.2 Threshold-conditioned Fitness-Violation Correlation (FVC_tau)
P0 normalized violation v_tau(x)=max(AGSR(x)-tau,0)/tau.
FVC_tau = Spearman rho(f(x),v_tau(x)).

Interpretation: how the intrinsic objective-constraint antagonism is ACTIVATED by a particular threshold. Do not say the underlying physical f-g relation changes when only tau changes.

### 6.3 Violation-Distance Correlation (VDC)
For infeasible designs, correlate violation magnitude with nearest-feasible distance under declared physical distance.
Supporting descriptor; high value indicates violation magnitude contains information about distance back to feasibility under this protocol.

## 7. Mathematical threshold-family invariants
For P_tau=(X,f,g,tau) with X,f,g,mu,d fixed and tau1<=tau2:
- F_tau1 subseteq F_tau2;
- FR nondecreasing under relaxation;
- minimization optimum cannot worsen;
- pointwise distance to feasibility cannot increase;
- fixed-objective descriptors such as AC1 are invariant;
- raw rho(f,g) invariant;
- common-absolute-cutoff mass M_tau(c) nondecreasing.

These are implementation/sanity checks, NOT empirical novelty.
No monotonic theorem is claimed for NF_delta, RFBC, FVC_tau, Q_eps, FDA_F, or finite-budget solver response. See `Manuscript_A_mathematical_backbone_v1.md` for proofs/counterexamples.

## 8. Operational Random Search validation
For B iid proposals from actual measure mu_RANDOM and target T_eps:
P(success)=1-(1-U_eps)^B.

P0 uses B=600. At eps=1%, landscape-derived predictions lie within Wilson 95% confidence intervals of observed 30-run Random success for all 8 instances.
This validates operational meaning for memoryless iid sampling only. Do not extrapolate directly to adaptive algorithms.

## 9. Representation audit
Original I1->I3 is NOT a pure granularity experiment because I3 adds h_B=8 h.
Define I3°: I3 2.5-MW steps but durations {1,2,4} as I1.
I3° subset I3 and I3 exact discretized optimum uses h=1, therefore I3° has the same exact discretized optimum as I3 by set inclusion.

41W final-kernel control:
- I1: catalogs 341; FR .374508; NF_5 .928181; RFBC .05586; AC1 .9636365; FVC -.738083; Q5 .051375; FDA_L1 .609516.
- I3°: catalogs 1281; FR .369071; NF_5 .947024; RFBC .03482; AC1 .9607613; FVC -.734907; Q5 .053085; FDA_L1 .600677.
- I3: catalogs 1701; FR .399249; NF_5 .948661; RFBC .04458; AC1 .9474199; FVC -.736576; Q5 .037171; FDA_L1 .698309.

Allowed claim: within-bounds refinement can multiply catalog cardinality without comparably transforming most global landscape descriptors; local feasibility/boundary geometry can still change.
No causal solver-response claim for refinement because full I3° solver campaign is absent.

## 10. Solver response
Solver response is multidimensional and budget-conditioned. Main outputs:
- absolute regret relative to discretized optimum;
- relative gap where useful;
- thresholded success;
- convergence trajectory;
- unique evaluations/duplicates.

No single response scalar is called universal hardness.
Primary controlled AGSR claim uses absolute median regret to avoid moving-denominator artifacts.
Normalization-robust P0 pattern for AGSR .20->.10 across 100/200/300MW:
- GWO improves all three;
- GA worsens all three;
- Random worsens all three;
- other algorithms mixed or metric-sensitive.

## 11. Sampling / estimation outside enumerable P0
Two streams:
A) reference-sample stream from declared mu_can: FR, FVC, Q/U, FDA_F, distance-to-feasibility where computationally feasible.
B) explicit transition stream: NF_delta, RFBC, AC1 from structural neighborhoods/random walks, not kNN density.

No universal N is fixed. External analyses must report nested sample-size stability or repeated-sample uncertainty.
P0 empirical calibration at N=5000 is only calibration, not a theorem.

Recommended uncertainty:
- FR/U: Wilson/score interval for iid sampling;
- Q: conditional feasible denominator + interval;
- correlations: bootstrap or repeated samples;
- NF_delta: focal-design bootstrap/repeated focal samples;
- RFBC/AC1: independent-walk variability + step-size sensitivity.

## 12. External confirmation eligibility
A numerical external anchor is eligible only if:
1. independent published model;
2. code and required input data can be audited;
3. evaluator/formulation can be reproduced without undocumented reconstruction;
4. reference measure/design domain can be declared before seeing desired relationship;
5. any threshold or perturbation used is native/defensible in the external model;
6. no post-hoc retuning to reproduce P0 patterns;
7. if operation is optimized internally, design-level value-function analysis is used only if mathematically justified and explicitly declared.

If these conditions fail, the model may be used for structural triangulation but not numerical confirmation.

## 13. Development vs confirmation
P0 = development/calibration evidence.
External numerical model(s) = confirmatory only after this v2 protocol.
External structural anchors (e.g. GeoH2, independent MILP formulations) support the physical-richness-vs-formulation argument but do not validate P0 numerical landscape relationships.

## 14. Decision/reference ledger
Literature anchors (DOIs verified during development; re-resolve via official publisher/Crossref before submission):
- fitness landscape survey: Malan & Engelbrecht 2013, 10.1016/j.ins.2013.04.015
- broader landscape review: Malan 2021, 10.3390/a14020040
- exploratory landscape analysis: Mersmann et al., 10.1145/2001576.2001690
- mixed-variable ELA: Prager & Trautmann, 10.1109/TEVC.2024.3399560
- constrained landscape characterization: Malan et al., 10.1109/CEC.2015.7257045
- feasibility/boundary landscape metrics: Muñoz-Herrera & Suchan, 10.3390/e24010053
- neighbourhood feasibility concept: van der Westhuyzen & van Vuuren, 10.7166/34-3-2945
- violation landscape / constraint handling: Malan & Moser, 10.1162/evco_a_00222
- autocorrelation landscape: Weinberger, 10.1007/BF00202749; Weinberger & Stadler, 10.1006/jtbi.1993.1120
- FDC limitations: Tomassini et al., 10.1162/1063656054088549
- random search: Solis & Wets, 10.1287/moor.6.1.19
- statistical comparison of algorithms: Garcia et al., 10.1007/s10732-008-9080-4
- benchmark methodology: MIPLIB 2017, 10.1007/s12532-020-00194-3
- feasibility rules: Deb, 10.1016/S0045-7825(99)00389-8
- simulation constraint taxonomy: Le Digabel & Wild, 10.1007/s11081-023-09839-3
- Wilson interval: Newcombe 1998, 10.1002/(SICI)1097-0258(19980430)17:8<857::AID-SIM777>3.0.CO;2-E
- moving-block bootstrap for dependent observations: Künsch 1989, 10.1214/aos/1176347265
- stationary bootstrap: Politis & Romano 1994, 10.1080/01621459.1994.10476870

Important: citations justify concepts/method families. Study-specific numerical choices (m=41, delta=5%, walk length, eps panel) are justified by sensitivity/stability, not falsely attributed to literature.

## 15. Prohibited interpretations
- Do not say low FR means globally fragmented feasibility.
- Do not say high AC1 proves convexity/unimodality/ease.
- Do not say constraint relaxation must make finite-budget search easier.
- Do not compare Q_eps across moving tau as absolute quality abundance.
- Do not call FDA_F canonical FDC or a causal hardness metric.
- Do not call I1->I3 a pure granularity experiment.
- Do not use nominal search-space cardinality as a hardness scalar.
- Do not generalize algorithm rankings beyond tested implementation/budget/domain.
- Do not claim external numerical validation until eligibility conditions are actually met.

## 16. Frozen interannual confirmation protocol — A4 hardened design
Purpose: test transfer of P0 relationships across meteorological realizations while preserving the same mathematical formulation/representation whenever the source-equivalence route permits it. Amendment A4 supersedes the earlier 8-year selection and mechanism-conditioned Bridge-B authorization before any confirmatory-year weather series were retrieved.

### 16.1 Confirmatory years selected BEFORE data inspection
Site coordinates remain 41.70 N, 110.43 E. Development year: 2008.

NASA POWER's official Hourly API documentation states hourly UTC/LST availability from 2001-01-01. The frozen confirmatory cohort is therefore the maximal symmetric complete-calendar-year window around the 2008 development year permitted by that start date:

**2001, 2002, 2003, 2004, 2005, 2006, 2007, 2009, 2010, 2011, 2012, 2013, 2014, 2015**.

Thus N_year=14. The selection rule is deterministic and was fixed before retrieving any of the 14 hourly series. No year may be removed because it weakens a P0 relationship.

Leap-year handling follows A3: primary analyses use exactly 8,760 hours; remove exactly the 24 timestamps of 29 February in 2004 and 2012, without interpolation. Primary wind remains measured WS50M. The 105-m extrapolation remains development-stage sensitivity only.

### 16.2 Source gate and anti-selection rule
**Route A — same-pipeline interannual confirmation.** Retrieve 2008 using the exact intended current NASA POWER request/preprocessing pipeline and compare against frozen `hourly_2008.csv`. If exact/rounding-compatible equivalence is established under the predeclared Gate-A rules, analyze the 14 years as same reconstructed-pipeline interannual confirmation.

**Route B — source-version + interannual replication.** If numerical equivalence fails but the current service retains the same physical variables (WS50M, T2M, ALLSKY_SFC_SW_DWN), coordinates, hourly UTC semantics and documented units, source authorization is based ONLY on source/data-integrity criteria. The 2008-current analysis is retained as a source-version bridge diagnostic whether it supports or contradicts P0. Optimization/landscape/solver outcomes may NOT determine whether Route B is authorized.

Stop Route B only if source semantics/integrity fail independently of optimization outcomes (e.g. unavailable required variable, unverifiable UTC semantics, undocumented required transformation, systematic missingness incompatible with the frozen evaluator).

Route B must be described as an independent current-NASA-POWER source-version + interannual replication, NOT as exact same-pipeline hold-out.

Audit status 2026-12-15: official NASA POWER documentation confirms Hourly API UTC/LST availability from 2001-01-01 and that explicit `time-standard=UTC` returns archive UTC without LST conversion. The frozen 2008 CSV solar timing is independently UTC-consistent. Original API/product release remains unrecorded; numerical Gate A remains pending because direct API retrieval is inaccessible in this runtime.

### 16.3 Structural confirmation
For every accepted year, hold theta, R, costs, dispatch and all non-weather settings fixed. Change only the annual weather realization within Route A; under Route B interpret the evidence as source-version + weather replication.

Primary 200-MW threshold family: tau={0.10,0.15,0.20,0.25,0.30}.
Report FR, NF_delta, RFBC, AC1, raw rho(f,AGSR), threshold-conditioned FVC, VDC, common-absolute-cutoff masses, and Q/U only under their declared within-instance interpretation. FN10 remains a relevant sample-based robustness descriptor with k/density sensitivity, not the primary transfer-oriented local-neighbourhood metric.

Mathematical nested-set invariants are implementation/sanity checks. Frozen empirical structural predictions for tau .20 -> .10 are:
- S1: Delta NF_delta < 0;
- S2: threshold-conditioned Delta FVC < 0.
RFBC direction is not confirmatory because its P0 dose-response is non-monotone.

### 16.4 Focused solver confirmation
Frozen algorithms: GWO, GA, RANDOM.
Primary threshold intervention: tau .20 -> .10.
Budget: B=600 requested evaluations; 30 replicate IDs 42–71 per algorithm/year/tau; unchanged decoder, feasibility rule and hyperparameters.

For each year/tau obtain the exact optimum on the frozen 0.01-MW discretized reference domain. Primary solver endpoint is absolute regret r=f_best-f*_discretized. Define year-level effect:
Delta_r(A,y)=median_run r(A,y,.10)-median_run r(A,y,.20).

Frozen P0-derived directions:
- GWO: Delta_r < 0;
- GA: Delta_r > 0;
- RANDOM: Delta_r > 0.

Contradictory years remain in all analyses.

### 16.5 Cross-year statistical interpretation
Year, not stochastic run, is the unit of meteorological generalization. The primary evidence is the fixed 14-year replication pattern:
- all year-level effects;
- median and IQR;
- count in the P0-predicted direction;
- separate 2001–2007 and 2009–2015 summaries;
- seven symmetric-distance pairs around 2008 as temporal-balance sensitivity.

Because adjacent annual weather realizations are not assumed iid, exact Wilcoxon/sign-test p-values are sensitivity analyses only, not the primary confirmation basis. If dependence-aware interval sensitivity is reported, preserve the pre/post temporal segments in moving-block resampling and report block-length sensitivity; see `Manuscript_A_holdout_statistical_plan_v2.md`.

Secondary solver outcome: success <=0.5% relative to each year/tau discretized optimum; <=1% sensitivity, with within-year Wilson intervals. These moving relative targets are solver-response measures only, not cross-tau absolute-quality masses.

### 16.6 Scope
Route A tests interannual transfer within the same reconstructed weather pipeline and fixed formulation. Route B tests source-version robustness plus interannual transfer. Neither establishes cross-formulation numerical validity. Independent formulations such as GeoH2/exact MILP models remain a distinct structural-triangulation layer unless they separately satisfy the frozen numerical-anchor eligibility criteria.

