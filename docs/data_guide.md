# Data guide

The archived CSV headers retain the original notation to make it possible to compare the public files with the computational records. The following names are particularly useful when navigating the code and outputs.

| Field or label | Meaning |
|---|---|
| Li-R | Reconstructed wind–photovoltaic–electrolysis–battery formulation |
| EXT; P0 in older files | Extended formulation; P0 is a historical identifier, not another model |
| `domain` | 0: electrolyzer 5–100 MW; 1: 50–100 MW |
| `battery` | 0: linked battery catalogue; 1: expanded power/duration catalogue |
| `dispatch` | 0: reconstructed dispatch; 1: extended dispatch |
| `tau`, `agsr` | Export threshold and annual grid-sales rate (fraction) |
| `eps` | Relative economic target tolerance (fraction) |
| `f`, `lcoe`, `reference`, `lcoe_star` | Electricity cost or reference cost, CNY/kWh |
| `g`, `FR`, `mass`, `target_mass`, `common_mass` | Export ratio, feasible ratio, or target fraction as indicated by the header |
| `K`, `target_count`, `common_K`, `common_count` | Number of target designs |
| `budget`, `unique`, `duplicates` | Requested, distinct and repeated physical design evaluations |
| `wind_mw`, `electrolyzer_mw`, `battery_mw`, `battery_duration_h` | Physical sizing coordinates in MW and h |
| `grid_YYYY_bd.npz` | Fine wind grid for year YYYY, battery level b and dispatch level d; `w`, `e`, `p`, `h` identify the coordinates; `f`, `g`, `load`, `grid` contain annual outcomes |

See the corresponding script for exact array orientation, column units and numerical tolerances. `effect_pp` and summary percentage-point fields are 100 times differences of fractions; do not multiply them again. All stochastic budgets count requests, not necessarily distinct configurations or runtime.

## Where the main results are stored

- Original constraint study: `results/interannual/structural_YYYY.csv`, `exact_YYYY.csv`, `solvers_YYYY.csv`, `target_mass_YYYY.csv` and `results/interannual_analysis/`.
- Factorial cells and interactions: `experiments/Factorial_Revision_Final/results/profiles.csv`, `effects.csv`, `search_checkpoints.csv.gz`, `search_effects.csv` and `unique_budget_bounds.csv`.
- Cardinality and synthetic controls: `experiments/Revision_Controles/results/matched.csv`, `permuted.csv`, `relative_budget.csv`.
- Export bounds and height: `experiments/Revision_Controles/results/bounds.csv`, `height.csv`.
- Economic tolerance and common cutoff: `experiments/target_sensitivity/target_sensitivity.csv`, `matched_common_probability.csv`, `search_sensitivity.csv`.
- Export versus curtailment: `experiments/operating_policy/policy_profiles.csv`, `policy_effects.csv`, `policy_effect_summary.csv`, `screening_totals.csv`.
- Engineering consequences and statistical sensitivity: `results/engineering/` and `results/statistical_sensitivity/`.

The exported model is the original notebook, not a newly reimplemented simulation. The public-facing scripts have been reformatted to improve readability; the original frozen source is kept unchanged. The formatting manifest records the source archive, original and formatted hashes, and the few explicit portability/presentation changes.
