# csdrop

Code for the paper

> **Simultaneous Margin-Specific Variable Selection for Competing Risks with Dependent Dropout and Administrative Censoring**

The proposed method fits cause-specific Cox models for the competing events and a Cox model for dropout, links the first-event time and the dropout time by a survival copula, and treats administrative censoring as a separate, independent censoring mechanism. Covariates are selected separately for each margin with the Gaussian seamless-L0 (GSELO) penalty. The method is then run over a sensitivity set of Kendall's τ values, and it reports robust supports, possible supports, and bounds on the cumulative incidence functions (CIFs).

The repository contains the estimator, the code for all simulation studies (Experiments A to H and the larger-dimension cells P01–P24), the lung adenocarcinoma (TCGA-LUAD) analysis, and the scripts that produce the figures and tables of the paper and the Web Appendix. In the paper the proposed method is called CopCR, and the same method under the independence copula is called CR-GSELO.

## Requirements

| Component | Used for | Version used |
|---|---|---|
| MATLAB | proposed method, two-margin comparator, Wald refits | R2025b (no toolboxes required) |
| R | data generation, calibration, lasso comparators | 4.5.1 (4.4.3 in the first runs) with `glmnet` (≥ 5.1), `survival` |
| Python 3 | pseudo-true values, TCGA analysis, summaries, figures | `numpy`, `scipy`, `pandas`, `matplotlib` |

The simulation studies were run as LSF job arrays on a computing cluster (`lsf/`). Each job script records the number of tasks and the queue that was used, and the scripts can be adapted to other schedulers.

## Repository layout

```
matlab/csm/        proposed estimator (likelihood, GSELO path, Algorithm S1, sensitivity set, bootstrap)
matlab/csm/test/   reference dataset and values for csm_selftest
matlab/            simulation drivers (run_*_fits.m), comparator adapter, true CIFs, partitions
matlab/app/        MATLAB checks of the TCGA-LUAD analysis
R/                 scenarios, data generation, calibration, lasso and Fine-Gray lasso comparators
python/            Python reference implementation of the estimator (csm.py) and data generation
pseudotrue/        pseudo-true parameters on large samples (support leakage, robust targets)
application/       TCGA-LUAD cohort construction, analysis, bootstrap, and the cohort patient list
analysis/          summaries of the simulation output
tables/            LaTeX tables of the paper and the Web Appendix
figures/           figures of the paper and the Web Appendix
lsf/               cluster job scripts (lsf/rerun/ for the simulation studies)
timing/            computing time of all methods on one computer (Web Appendix D.5)
scenarios.csv      simulation scenarios with the calibrated dropout and administrative constants
fit_plan.csv       which fits are run for each experiment
```

## Quick check of the estimator

In MATLAB, from the repository root,

```matlab
addpath(genpath('matlab'));
csm_selftest
```

This checks the copula derivatives and the analytic scores against finite differences, checks the factorization under the independence copula, and compares the fit on a reference dataset with the values in `matlab/csm/test/ref_values.json`. The reference values were computed with the Python implementation (`python/mkref.py`).

## Simulation studies

The paper reports sample sizes n ∈ {400, 600}. The experiment names below are those of the paper. Some file names use earlier internal names, which are listed in the last column.

| Paper | Content | Job arrays (`lsf/rerun/`) | Cells or output |
|---|---|---|---|
| Experiment A | selection and estimation, n ∈ {400, 600}, p ∈ {10, 40}, τ0 ∈ {0, 0.2, 0.5}, moderate and strong signals | `genABS`, `compABS`, `propAB`, `liu` | cells A01–A24 |
| Experiment B | censoring mechanisms and model misspecification, one factor at a time from n = 600, p = 10, moderate signals, τ0 = 0.5 | `genABS`, `compABS`, `propAB`, `propB2`, `propS`, `liu`, `genV`, `compV`, `propV` | cells B01–B08, S01–S07 ("Study 2"), V01–V02 |
| Larger dimension | n ∈ {400, 600}, p ∈ {100, 200} | `genP`, `compP`, `propP`, `propPg`, `liuP` | cells P01–P24 |
| Experiment C | analysis over the Frank grid on the Experiment A datasets | `path1`, `path2` | `results/path/` (Exp C) |
| Experiment D | misspecified copula family and event-type-dependent dropout | `pathB` | `results/pathB/` (Exp C-B) |
| Experiment E | τ-dependent dropout effect, n = 600 | `expD`, `expDm` | `results/expD/`, `results/expDm/` (Exp D) |
| Experiment F | coverage of the Imbens–Manski and envelope intervals | `expF` | `results/expF/` |
| Experiment G | near-tie grid {0.4, 0.45, 0.5}, Theorem 4(v) | `expG` | `results/expG/` |
| Experiment H | grid refinement 0:0.025:0.5, Theorem 5 | `expH` | `results/expH/` |
| Tuning pilot | replications 1001 to 1100 of six cells with n = 600, which the simulations above do not use | `lsf/pilot.lsf` | `results/pilot/` |

The comparators follow their original published procedures, including their own tuning. The cause-specific lasso uses `glmnet` with BIC on unpenalized refits or 10-fold cross-validation. The two-margin method of Liu et al. (2026) is fitted once for each cause with the same MATLAB code (`matlab/fit_prop_adapter.m`).

### Running the simulations

`lsf/rerun.sh` runs all simulation studies from scratch on an LSF cluster. Run it from the repository root:

```bash
bash lsf/rerun.sh preflight   # modules, R packages, MATLAB, disk space, and the files listed in MANIFEST.md5
bash lsf/rerun.sh smoke       # one replication of every driver in smoke/, compared with an earlier run (OLD=~/csdrop_v22)
bash lsf/rerun.sh submit      # datasets, fits, and refits, with their dependencies
bash lsf/rerun.sh status      # completeness of every array, from the output files of every task
bash lsf/rerun.sh resubmit    # only the missing tasks of arrays that are no longer pending or running
bash lsf/rerun.sh pack        # the results without the datasets
```

The arrays, with their queues, wall times, and dependencies, are listed in `lsf/rerun/arrays.txt`, and `python3 lsf/rerun/make_lsf.py` writes the job scripts of `lsf/rerun/` from this table. The datasets are written to `data/<cell>/rep_<r>.csv` (about 20 GB), and every method reads the same files. The fits are written to `results/`. The job ids are recorded in `logs/rerun_jobs.txt`, so `submit` and `resubmit` can be repeated safely.

`scenarios.csv` is written by `build_scenarios()` of `R/scenarios.R` and holds, for every cell, the calibrated dropout multiplier, the administrative time, and the seed of the data generation (`base_seed`). The calibration constants come from `calibrate_cell()` of `R/calibrate.R`, and the array `calcheck` recomputes them with `R/rerun_calcheck.R` without changing `scenarios.csv`. Every R job sources `lsf/rerun/r_env.sh`, which loads the R version of the first runs (R 4.4.3 for the cells A, B, and S and the calibration, R 4.5.1 for the other cells) and sets the personal library that holds `glmnet` 5.1 built under that version. Edit its two library paths on another cluster.

### Summaries

Every summary reports the fits selected by the tuning rule of Section 5, EBIC with gamma_E = 1 over the sparsity grid gamma_P in {0, 0.025, 0.05, 0.075, 0.10, 0.125, 0.25, 0.5}. This rule was chosen in the tuning pilot (`lsf/pilot.lsf`, summarized by `Rscript R/pilot_eval.R`). The fits also record gamma_E = 0, 0.25 and 0.5, and the scripts that read several criteria accept `--crit=EBIC0.25` (say) to report another one.

```bash
python3 analysis/agg_metrics.py . results/summary/metrics   # Experiments A and B and the larger dimension: selection, estimation, ISE, and the LaTeX tables
python3 analysis/agg_metrics.py . results/summary/metrics . --tables-only   # rebuild the LaTeX tables from the saved CSV files
for c in BIC EBIC0.25 EBIC0.50; do python3 analysis/agg_metrics.py . results/summary/metrics_$c --crit=$c; done   # the same measures for the other EBIC coefficients
python3 analysis/agg_largep.py . results/summary/largep    # larger dimension: coefficient estimation
python3 analysis/agg_largep_ebic.py . prop_gamma           # larger dimension: EBIC_1 and the Chen-Chen gamma_E
awk 'FNR==1 && NR!=1 {next} {print}' results/path/*.csv  | gzip > results/path_all.csv.gz
awk 'FNR==1 && NR!=1 {next} {print}' results/pathB/*.csv | gzip > results/pathB_all.csv.gz
awk 'FNR==1 && NR!=1 {next} {print}' results/expD/*.csv  | gzip > results/expD_all.csv.gz
awk 'FNR==1 && NR!=1 {next} {print}' results/expDm/*.csv | gzip > results/expDm_all.csv.gz
python3 analysis/agg_path.py   results/path_all.csv.gz   results/summary/path    # Experiment C
python3 analysis/agg_pathB.py  results/pathB_all.csv.gz  results/summary/pathB results/pseudotrue/pathB_targets.json   # Experiment D
python3 analysis/agg_expD.py   results/expD_all.csv.gz   results/pseudotrue/expD_targets.json results/summary/expD     # Experiment E, strong signals
python3 analysis/agg_expD.py   results/expDm_all.csv.gz  results/pseudotrue/expEm_targets.json results/summary/expDm   # Experiment E, moderate signals
python3 analysis/agg_expF.py   results/expF results/summary/expF                 # Experiment F
python3 analysis/agg_expF.py   results/expG results/summary/expG                 # Experiment G
python3 analysis/agg_expH.py   results/expH results/summary/expH                 # Experiment H
python3 analysis/agg_sandwich.py results/path_all.csv.gz results/expD_all.csv.gz results/pseudotrue/expD_targets.json results/summary/sandwich   # Corollary 2
Rscript R/pilot_eval.R             # the tuning pilot: results/pilot/pilot_summary.csv
```

In `agg_metrics.py` the event part is the sum over the two event margins and the dropout part is the dropout margin. Leak counts the falsely selected covariates that are active in the other part (Z2, Z4, Z7 for an event margin and Z1, Z3, Z5, Z6 for the dropout margin), and Noise counts the remaining false positives. Joint is the proportion of replications in which the supports of all three margins are recovered. MPL has no dropout margin, so only its event part is reported. Full (the unpenalized joint model with all covariates, fit `FULL` of `matlab/run_liu_fits.m`) and Oracle (fit `ORACLE`, the true supports) are reported only by their MSE.

The pseudo-true values that define the targets of Experiments C to E and the support-leakage figure are computed in `pseudotrue/` from samples of 40,000 observations. Run the scripts from `results/pseudotrue/`, for example

```bash
mkdir -p results/pseudotrue && cd results/pseudotrue
python3 ../../pseudotrue/path.py strong 0.5 40000 10      # Web Figure of the support leakage
python3 ../../pseudotrue/path.py moderate 0.5 40000 10
python3 ../../pseudotrue/firstorder.py strong 0.5 40000 10
python3 ../../pseudotrue/indep_check.py strong 0.5 40000   # independent covariates do not leak (Proposition 2(i))
python3 ../../pseudotrue/expD_targets.py                   # Experiment E, strong signals
python3 ../../pseudotrue/expEm_targets.py                  # Experiment E, moderate signals
python3 ../../pseudotrue/expV_targets.py                   # cells V01-V02
python3 ../../pseudotrue/pathB_targets.py ../../scenarios.csv   # Experiment D, robust targets under misspecification
for s in strong moderate; do for m in 1 2 4 8; do for mode in cov nocov; do
  python3 ../../pseudotrue/info_tau.py fit $s 40000 $m $mode info; done; done; done
python3 ../../pseudotrue/info_tau.py table info            # Web Table of the profile curvature (Proposition 1)
```

### Computing time

`timing/run_timing.sh` times every method on one computer. It uses the first replicates of the scenarios A15 and A21 (n = 600, moderate signal, Frank copula with tau0 = 0.5, and p = 10 or 40), which are the same data sets as in the main simulation. The script generates the data, runs the two lasso comparators in R, runs CopCR, CR-GSELO, MPL, Full, Oracle, and CopCR over the association grid in MATLAB with one computational thread, and summarizes the times. It also checks that the selected supports equal those of the main runs (`timing/cluster_supports.csv`).

```bash
cd timing
REPS=20 bash run_timing.sh            # the Web Table of Web Appendix D.5
REPS=20 bsub < timing_seadragon.lsf   # the same as one LSF job on one core, as reported
```

The reported times (`timing/results_20reps.csv`) come from the LSF job on one core of an Intel Xeon Gold 6132 processor (`timing/results_20reps_machine.txt`). The selected supports agreed with the main runs for all 40 data sets.

### Figures and tables

The scripts in `figures/` and `tables/` read the summaries from `results/` (or from the directory in the environment variable `CSDROP_RESULTS`) and write to `output/figures/` and `output/tables/`.

| Script | Output |
|---|---|
| `analysis/agg_metrics.py` | Tables 1 to 4 and the Web Tables of the variable selection in Experiments A and B and the larger dimension (in `results/summary/metrics/`) |
| `tables/build_est.py` | Web Tables of the coefficient estimation in Experiment A and the larger dimension |
| `tables/build_extra.py` | Web Tables of the additional comparators in Experiment A (CopCR treating administrative censoring as dropout, lasso with BIC or cross-validation, Fine–Gray lasso) |
| `tables/build_sens.py` | Web Tables of Experiments C to H and of the profile curvature |
| `tables/build_tuning.py` | Web Tables of the tuning pilot and of the EBIC coefficient |
| `timing/run_timing.sh` | Web Table of the computing time (Web Appendix D.5) |
| `figures/fig_sens.py` | Figure 1 |
| `figures/fig_tcga.py` | Figure 2 |
| `figures/fig_leak_supp.py` | Web Figure of the support leakage |

## Lung adenocarcinoma application

The patient-level data are public and are not redistributed here. Download

* the patient table `data_clinical_patient.txt` of the cBioPortal study `luad_tcga_pan_can_atlas_2018` (https://www.cbioportal.org), and
* `TCGA.LUAD.sampleMap/LUAD_clinicalMatrix` from the UCSC Xena browser (https://xenabrowser.net), saved as `LUAD_clinicalMatrix.tsv`,

and place both files in `application/data/`. Then

```bash
cd application
python3 make_clinical.py data/data_clinical_patient.txt data/clinical.csv   # 498 patients of data/cohort_patient_ids.txt
python3 export_cohorts.py              # analysis cohorts (433 and 474 patients) for MATLAB
python3 run_orig.py                    # supports, hazard ratios, and CIFs of the ten analyses
python3 run_orig_curve.py              # CIF curves for Figure 2
python3 run_partitions.py              # baseline partitions
python3 part_tables.py                 # Table 6 and the Web Table of the baseline partitions
python3 boot_path.py 0 200             # bootstrap over the sensitivity set
python3 boot_an.py                     # selection frequencies, bounds, Imbens-Manski and envelope intervals (Table 7)
python3 censor_compare.py              # dropout versus administrative censoring (Web Appendix E)
python3 misclass_path.py none 0 1      # original classification, reference for the next two lines
python3 misclass_path.py sym10 1 101   # reassigned censoring types, one of the five settings in the script
python3 misclass_an.py                 # misclassification sensitivity (Web Appendix E)
python3 tcga_prof.py                   # profile log-likelihood of Kendall's tau (Section 6.2 and Web Appendix E)
```

Outputs are written to `application/out/`. On seadragon, after the three cohort scripts above (`make_clinical.py`, `export_cohorts.py`, and `make_boot_idx.py`), the analyses can be submitted as LSF jobs from the repository root, with a Python virtual environment in `~/venvs/csdrop_py` that has `numpy`, `scipy`, and `pandas`:

```bash
mkdir -p logs
bsub < lsf/tcga_full.lsf                                     # run_orig.py and run_orig_curve.py
bsub < lsf/tcga_boot_py.lsf                                  # boot_path.py, 40 tasks of 5 resamples
bsub -w "done(tcgafull) && done(tcgabootpy)" < lsf/tcga_an.lsf   # boot_an.py
bsub < lsf/tcga_misclass.lsf                                 # misclass_path.py, all settings in 101 tasks
```

The same analyses can be run in MATLAB with `matlab/app/tcga_check.m` and `matlab/app/tcga_path_check.m`, and the cluster bootstrap with `lsf/tcgaboot.lsf`, summarized by `lsf/tcgaagg.lsf` (`matlab/agg_tcga_boot.m`, which also reports the intervals with standard errors from the normalized interquartile range of the bootstrap replicates). The expected output is listed in `matlab/app/*_expected_python.txt`. `python3 make_boot_idx.py` writes `application/data/tcga_boot_idx.csv`, the bootstrap resampling indices used in the paper and read by `matlab/run_tcga_boot.m`.

## License

MIT License. See `LICENSE`.
