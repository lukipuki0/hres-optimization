# The Anatomy of Optimization Difficulty in Hybrid Renewable–Hydrogen Systems

Research data and computational code accompanying the manuscript. The study examines how capacity-sizing decisions and operating policies influence constrained search, economic target accessibility and analytical infeasibility screening.

## Contents

- `source/`: the frozen model notebook, meteorological records, original interannual scripts, source provenance and pre-specified statistical protocol. The notebook and frozen scripts are retained in their original form to preserve their recorded hashes.
- `experiments/formulation_comparison/`: reconstruction of the published Li et al. problem and its comparison with the extended formulation using the 2008 development data.
- `experiments/Factorial_Revision_Final/`: the post-hoc eight-cell factorial experiment, physical design grids, five search strategies and search checkpoints.
- `experiments/Revision_Controles/`: matched-cardinality, permuted-landscape, relative-budget, wind-height and analytical screening controls.
- `experiments/target_sensitivity/` and `experiments/operating_policy/`: sensitivity to economic target tolerance and the alternative post-dispatch curtailment scenario.
- `results/`: individual interannual runs, references, statistical summaries, engineering results and numerical consistency checks. The factorial and control results remain beside their corresponding scripts.
- `scripts/`: short entry points for preparing inputs and regenerating the main numerical summaries.

The repository retains a few legacy directory and column names because they are used by the archived implementations. Their meanings are documented in [the data guide](docs/data_guide.md). The development year is 2008; the pre-specified constraint study uses 2001–2007 and 2009–2015. The factorial study and subsequent controls are exploratory, not independent validation.

## Quick start

Use Python in a fresh virtual environment. The recorded environment for the original interannual campaign is in `results/interannual/execution_binding.json`. The dependency list is a starting point, not a fully reconstructed historical lockfile. Numerical equivalence across arbitrary library versions is not guaranteed.

```bash
python -m venv .venv
# Activate the virtual environment for your operating system.
python -m pip install -r requirements.txt
python scripts/reproduce_tables.py
```

This recalculates the target-sensitivity and operating-policy tables from the archived grids and checkpoints. It does not repeat the original optimization or hourly dispatch. Results are written to `work/tables/`, leaving the archived outputs untouched. The scripts check the original factorial profiles and search outcomes before reporting the new contrasts.

## Re-running experiments

See [reproduction instructions](docs/reproduction.md) for the full experiments, dependencies and limitations. Some campaigns are computationally intensive. Run those in a separate checkout or working copy: the legacy scripts may overwrite results in their own directories. The 95,484,774-design reference enumeration is not stored as a complete flat table; its annual exact-grid summaries, inputs and enumeration code are provided instead.

## Data source

The hourly inputs are NASA POWER records for latitude 41.70° N, longitude 110.43° E. They include the 50 m wind-speed series, solar irradiance and surface air temperature. The original payloads and request metadata for the historical years, the processed 8,760-hour CSVs, and the frozen 2008 CSV are in `source/Manuscript_A_A4_holdout_package/`. The historical provenance manifest identifies the exact files. See <https://power.larc.nasa.gov/>. The original weather and complete dispatch model of Li et al. (2024) were not available; our numerical reconstruction is not a replication of their published optimum.

## Citation and reuse

Cite the accompanying manuscript and the meteorological data source. The manuscript DOI, author list and release DOI can be added when confirmed. The authors must select the applicable code license and confirm permission to distribute all contributed code before making the repository public. No third-party rights are transferred by this README.

For a map of the original model definitions, see [model guide](docs/model_guide.md). The checks performed on this release candidate are listed in [release checks](docs/release_checks.json).
