# Code for "Stable Causal Discovery via Directed Acyclic Graph Aggregation"

This folder contains the code for the simulation study in Section 6 of the paper and for the section "Additional Simulation Studies" of the supplementary material, together with the real data set analyzed in Section 7. The saved results of all simulation studies are provided in a separate archive, `simulation_results.zip`, described at the end of this file.

## Contents

| File | Description |
|---|---|
| `DAGgr.R` | Implementation of DAGgr (weighting, aggregation, pruning), the simulation driver, and the evaluation metrics |
| `data/sachs.data.txt.gz` | Protein-signaling data of Sachs et al. (2005) analyzed in Section 6 |
| `data/simulation_results.zip` | Saved simulation results in Section 5 |

## Requirements

R packages:

- `reticulate`, `pcalg`, `bnlearn`, `igraph`, `knitr`, `foreach`
- `clrdag`, `TLPDAG`, `dagbag`

`pcalg` also needs the Bioconductor packages `graph` and `RBGL`.

Python modules, called from R through `reticulate`:

- `numpy`, `pandas`
- `notears` (linear NOTEARS), `dagma` (linear DAGMA), `notime`

## Functions in `DAGgr.R`

| Function | Purpose |
|---|---|
| `.DAGgr_fit_all(X)` | Fits the nine candidate estimators: GES, PC, hill climbing, max-min hill climbing, constrained MLE, clrdag, NOTEARS-linear, DAGMA-linear, NOTIME |
| `DAGgr_weight(X, K, rept, lambda)` | Data-splitting weights (Algorithm 1): an 80/20 training/validation split repeated `rept` times |
| `DAGgr_vanilla(X, K, rept, lambda)` | Weighted average of the full-data candidate fits |
| `DAGgr_prune(res, type = "cutoff", cutoff)` | Thresholding at `cutoff` and pruning to a DAG (Algorithm 2) |
| `Simulation(para, A, seed)` | Generates the true DAG and the data, runs all methods over `M` replications, and computes DAGBag with `dagbag::score_shd` |
| `Evaluation(sim.res)` | Summary table (mean and standard error) of the average weights, squared error, FPR, FDR, FNR, MCC, KL divergence and SHD, also returned as LaTeX |

Adjacency matrices in the code are stored with rows as children and columns as parents: `A[i, j] != 0` means node `j` is a parent of node `i`.

## Running a simulation

Set `para` at the end of `DAGgr.R` and source the file. The fields of `para` are:

| Field | Meaning |
|---|---|
| `M` | Number of replications |
| `p`, `n` | Number of nodes and sample size |
| `K` | Number of candidate estimators (9) |
| `rept` | Number of data splits, `L` in the paper |
| `adjacency` | `"random"`, `"hub"` or `"chain"` |
| `signal` | `"strong"`: nonzero coefficients drawn from Unif([-1.5, -0.5] ∪ [0.5, 1.5]); `"weak"`: from Unif([-0.5, -0.1] ∪ [0.1, 0.5]) |

Settings used in the paper, all with `M = 200`, `K = 9` and `rept = 5`:

| Results | (`p`, `n`) | `signal` | `adjacency` |
|---|---|---|---|
| Section 6 of the paper | (100, 250) | `"strong"` | each of the three structures |
| "Additional Simulation Studies" in the supplement | (25, 100) and (100, 250) | `"strong"` and `"weak"` | each of the three structures |

For example:

```r
para <- list(M = 200, p = 100, n = 250, K = 9, rept = 5,
             adjacency = "random", signal = "strong")
sim.res  <- Simulation(para, seed = NULL)
eval_res <- Evaluation(sim.res)
eval_res$summary_table
```

`Simulation()` sets the random seed only when `seed` is an integer; with `seed = NULL`, as in the example at the end of the script, results vary from run to run within Monte Carlo error.

## Real data

`data/sachs.data.txt.gz` is a tab-separated text file with a header row and 853 observations of 11 phosphorylated proteins and phospholipids (Raf, Mek, Plcg, PIP2, PIP3, Erk, Akt, PKA, PKC, P38, Jnk). The data are from

> Sachs, K., Perez, O., Pe'er, D., Lauffenburger, D. A. and Nolan, G. P. (2005), "Causal protein-signaling networks derived from multiparameter single-cell data," *Science*, 308(5721), 523-529.

and this copy was downloaded from <https://www.bnlearn.com/book-crc/code/sachs.data.txt.gz>. In the paper, all measurements are log-transformed before the analysis.

```r
sachs <- read.table(gzfile("data/sachs.data.txt.gz"), header = TRUE)
X <- log(as.matrix(sachs))
```

## Saved simulation results

`simulation_results.zip` contains one R data file per simulation setting. Each file can be read with `load()`.

| Files | Results |
|---|---|
| `res_p100_n250_{random,hub,chain}_strong.RData` | Section 6 of the paper |
| `res_p{25_n100,100_n250}_{random,hub,chain}_{strong,weak}.RData` | "Additional Simulation Studies" in the supplement (twelve settings, including the three above) |
| `res_nongaussian_lambda_gamma.RData` | Non-Gaussian simulations in the supplement (`p = 10`, `n = 100`) for the pairs (lambda, gamma) = (0.1, 1), (0.3, 1), (0.5, 1), (1, 1), (0.3, 0.5), (0.3, 1.5) |
| `new_res_p100_n250_random_strong_L3_lambda1.RData`, `new_res_p100_n250_random_strong_L10_lambda1.RData` | Sensitivity analysis: `L = 3` and `L = 10` with `lambda = 1` |
| `new_res_p100_n250_random_strong_L5_lambda.RData` | Sensitivity analysis: `L = 5` with `lambda` = 0.1, 0.5, 3, 5 |

The twelve `res_p*` files each contain two objects:

- `eval_res`: `eval_res$summary_table` is the table of results for that setting (mean and standard error over the 200 replications).
- `sim.res`: a list with
  - `X_list`: the 200 simulated data sets (`n` by `p` matrices);
  - `A`: the true weighted adjacency matrix (rows are children, columns are parents);
  - `para`: the simulation settings;
  - `weight_arm`: the 200 by 9 matrix of DAGgr weights, with one named column per candidate;
  - `A_ges_list`, `A_pc_list`, `A_hc_list`, `A_mmhc_list`, `A_CMLE_list`, `A_clr_list`, `A_notears_list`, `A_dagma_list`, `A_notime_list`: the full-data estimate of each candidate in every replication;
  - `A_avg_list`: the DAGgr weighted average;
  - `A_pruned1_list`, `A_pruned2_list`, `A_pruned3_list`: the pruned DAGgr estimates at thresholds 0.5, 0.8 and 1 - 1/p;
  - `A_dagbag_list`: the DAGBag adjacency matrices.

```r
load("res_p100_n250_random_strong.RData")
eval_res$summary_table
```

The sensitivity-analysis files store the same kind of content in objects named `new.sim.res` and `new.eval_res`, and the files covering several tuning-parameter values hold one summary table per value in a list. The element names in the saved files differ from those returned by the current `Simulation()` (for example `A_ges_list` instead of `A_ges`), so `Evaluation()` in `DAGgr.R` should be applied to new output of `Simulation()` rather than to these files.
