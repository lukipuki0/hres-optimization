# Reading the physical model

The original notebook is the computational source of the study. The following zero-based cell indices identify the definitions used by the experiments; these indices are also recorded in the original loader scripts.

| Cells | Contents |
|---|---|
| 4, 6, 8 | Engineering, economic and search settings; scenario and seed definitions |
| 10 | Hourly weather input and calendar processing |
| 13 | Wind and photovoltaic power generation |
| 16 | Present-value and annualized-cost calculations |
| 18, 20 | Battery and electrolyzer dispatch, feasibility and scalar design evaluation |
| 28, 30 | Physical design representation, evaluation accounting and optimizer interface |
| 33, 37, 43 | Grey Wolf Optimizer, genetic algorithm and independent random search in the original study |
| 53 | Optimizer registry |
| 59, 60 | Physical equipment catalogues, vectorized grid evaluation and finite reference enumeration |

The factorial implementations in `experiments/Factorial_Revision_Final/structural.py` and `search.py` use the same archived model definitions for physical and economic parameters. They are separate implementations of the factorial dispatch and finite-grid search protocols. The later `operating_policy` script changes the export energy algebraically without modifying the original hourly dispatch.

The archived notebook includes development material that is not used in the final comparison. Keeping the original file intact preserves the hashes of the frozen experimental inputs.
