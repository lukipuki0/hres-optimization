# Reproducing the numerical experiments

All commands below assume the repository root as the current directory. Use a separate working copy for long reruns. The archived outputs are supplied for checking the published analyses without repeating all evaluations.

## 1. Original interannual study

The frozen scripts retain the original protocol and hashes. A small local-path wrapper is provided for a single year and stage:

```bash
python scripts/run_original_year.py landscape 2001 --out work/structural_2001.csv
python scripts/run_original_year.py reference 2001 --out work/exact_2001.csv
python scripts/run_original_year.py random-mass 2001 --out work/target_mass_2001.csv
```

Repeat for the 14 historical years where required. The reference stage uses the 0.01 MW wind grid by default. The random-mass stage uses the archived reference for the selected year. The original `search` stage reproduces the *original* search criterion; the later replay applies the common export tolerance actually validated for the final manuscript. Do not interpret the two as different independent campaigns.

```bash
python experiments/feasibility_replay/replay_tolerance.py --bundle-root source/Manuscript_A_A4_holdout_package --old results/interannual --out work/replay --full --workers 2
```

Omit `--full` for the six-run pilot. The original frozen runner `run_a4.py` is also included; it assumes the historical `/mnt/data` location and is not the preferred portable entry point. Its preflight and source-authorization records are retained for scientific provenance. No external weather requests are needed to analyse the supplied records.

To recompute the annual statistical summaries:

```bash
mkdir -p work
python source/Manuscript_A_A4_holdout_package/holdout_confirmatory_analysis_v2.py --root results/interannual --out-prefix work/interannual
```

## 2. Formulation comparison

```bash
python experiments/formulation_comparison/run_e5.py
python experiments/formulation_comparison/target_mass.py
python experiments/formulation_comparison/make_figures.py
```

The script names and model cell indices are preserved to match the original experiment. This is the development-year comparison, not an independent meteorological validation.

## 3. Factorial and subsequent controls

```bash
python scripts/prepare_inputs.py
FACTORIAL_INPUT="$PWD/experiments/Factorial_Revision_Final/source_archives" python experiments/Factorial_Revision_Final/structural.py
python experiments/Factorial_Revision_Final/search.py
python experiments/Factorial_Revision_Final/summarize.py
python experiments/Factorial_Revision_Final/figures.py
python experiments/Revision_Controles/controls.py
python experiments/Revision_Controles/physics.py
python experiments/Revision_Controles/summarize.py
python scripts/reproduce_tables.py
```

The environment-variable syntax shown is for POSIX shells; set `FACTORIAL_INPUT` to the absolute local `source_archives` directory on other platforms. The preparation script repackages the selected public source files into local input archives expected by the existing code. Archive container hashes will therefore differ from the historical private ZIPs even when the underlying source bytes are unchanged. Frozen source files themselves are not edited. The permuted-landscape and factorial searches use table lookups, not new dispatch simulations. Curtailment is an algebraic post-dispatch sensitivity, not a dynamic dispatch optimization.

The random-search audit can be rerun using the generated formulation-comparison archive:

```bash
python experiments/Factorial_Revision_Final/random_audit/audit_random_sampling.py 'experiments/Factorial_Revision_Final/source_archives/Manuscript_A_E5_Experimentacion.zip'
```

## 4. Engineering and additional statistical sensitivity

```bash
python experiments/engineering/energy_audit.py --package source/Manuscript_A_A4_holdout_package --results results/interannual --out work/engineering
```

The secondary statistics scripts and numerical consistency scripts are included with the original results in `results/statistical_sensitivity/` and `results/numerical_checks/`. To run the joint sensitivity analysis, first generate the original summaries with `--out-prefix work/secondary_statistics/reproduced` (create that directory beforehand), then run `experiments/secondary_statistics/outputs/audit_r3.py`. Run `audit_r5.py --energy results/engineering/energy_all_solutions.csv --out work/engineering` for near-reference comparisons. For the numerical checks, run `scripts/prepare_inputs.py` first; the `experiments/numerical_checks/` scripts read the archived annual outputs and write into `work/numerical_checks/`.

## Scope of release checks

The public release uses the recorded computational sources rather than a new implementation. Formatting-only changes were checked for Python abstract syntax tree equivalence before the explicitly documented path and plot-label changes. The lightweight table-reproduction entry point is checked separately; this does not constitute a full independent rerun of the original enumeration, searches, or all secondary scripts. Historical source protocols and run records document the original experimental design and execution.
