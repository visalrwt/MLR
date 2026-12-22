# RF–MLR Nested LOOCV Robustness Analysis

Descriptor-based QSAR modelling of a 21-ligand palladium complex training set, using
random-forest descriptor ranking followed by multiple linear regression (RF–MLR), with a
**two-level nested leave-one-out cross-validation (LOOCV)** to test how robust the model and
its descriptor choice are. The workflow also predicts 20 external-test ligands and ranks all
41 ligands together.

---

## Repository contents

| File | Description |
| --- | --- |
| `r1_c3_nested_loocv_Test_Set_20.ipynb` | The complete workflow: nested LOOCV, final full-data model, external predictions, and two publication-analysis modules that produce figures and tables. |
| `Training Set_21.csv` | 21 ligands × 65 columns: DFT descriptors plus the experimental target. |
| `Test Set_20.csv` | 20 ligands (L22–L41) × 62 columns: descriptors only, no experimental target. |

---

## Datasets

### `Training Set_21.csv`

- 21 ligands: L1–L21
- 65 columns: `Ligand Name`, `Exp_syn`, `Exp_anti`, the target `ΔΔG_Exp`, and 61 descriptors
- Target range: `ΔΔG_Exp` from −0.502 to +1.309

### `Test Set_20.csv`

- 20 ligands: L22–L41
- 62 columns: `Ligand Name` plus the same 61 descriptors
- Contains **no** experimental selectivity/target column, so only predictions can be reported

The modelling code intersects the two files automatically: only descriptors present in **both**
files, with at least one non-missing value and more than one unique value in the training set,
are used as features. That gives **61 usable descriptors**, which is also what the reported
fold counts are based on.

### Descriptor families

| Family | Example columns | Meaning |
| --- | --- | --- |
| Interaction energetics | `ΔG_int`, `E(RwB97XD)_int`, `ΔH(RwB97XD)_int`, `SP_E(RwB97XD)_int` | Complex interaction energy, enthalpy and their single-point (`SP_`) counterparts |
| Bond geometry | `BL(C28-Pd)`, `BL(C12-Pd)`, `BA (C28-Pd-C12)`, `BA(N-C-N)` | Pd–C bond lengths and bite/chelate angles |
| Buried volume | `%Vbur(3.0Å)`, `%Vbur(3.5Å)`, `%Vbur(4.0Å)` | Percent buried volume at three sphere radii |
| NPA charges | `NPA (C28)`, `NPA (C12)`, `NPA (Pd)`, `NPA (Cipso)`, `NPA (O)` | Natural population analysis charges |
| Mayer bond orders | `MC(C28)`, `MC(C12)`, `MC(Pd)`, `SP_MC(...)` | Mayer bond-order (MC) descriptors, full and single-point |
| Pd d-orbital description | `Occ.(dxy)_Pd` … `Occ.dz2)_Pd`, `E_dxy_Pd` … `E_dz2_Pd` | d-orbital occupancies and orbital energies at Pd |
| Donor–acceptor terms | `E_Pd(LP)-C28(LP*)`, `E_C28(LP)-Pd(LP*)`, `Occ._Pd(LP)`, `E_Pd(LP)` | NBO-style charge-transfer and lone-pair terms |
| Ligand frontier orbitals | `HOMO_L`, `LUMO_L`, `LU-HO_L`, `μ_L`, `η_L`, `SP_HOMO_L` … | Free-ligand orbital energies, gap, chemical potential and hardness |
| Other electronic | `MM_int`, `P(α)_int`, `DM_int`, `DM(SP)_int`, `HC(Cv)_int`, `E(S)_int` | Dipole moment, polarizability, heat capacity, entropy and related terms |
| Steric | `Tolman_CA_int`, `B1_Sp2`, `B5_Sp2`, `L_Sp2` | Tolman cone angle and Sterimol width/length parameters |

Naming convention: `_int` = computed for the full complex/interaction, `_L` = free-ligand value,
`SP_` = single-point value.

---

## Method

### Model

`RF → top-k descriptors → MLR`, where the MLR is a scikit-learn `Pipeline`:

1. `SimpleImputer(strategy="median")`
2. `StandardScaler`
3. `LinearRegression()`

Imputation and scaling are fitted **inside** each fold, on that fold's training data only.
The random forest is used only to rank descriptors (`n_estimators=500`, `max_features=1.0`,
`min_samples_leaf=1`); it is not the predictive model.

### Two-level nested LOOCV

- **Outer loop:** LOOCV over all 21 training ligands (21 outer folds).
- **Inner loop:** within each outer training set of 20 ligands, a full LOOCV (20 inner folds)
  selects the number of descriptors from `k ∈ {2, 3, 4, 5}`, choosing the `k` with the lowest
  pooled inner-LOOCV RMSE (ties go to the smaller `k`).
- **Per outer fold:** after `k` is fixed, descriptors are re-ranked by RF using all 20
  outer-training ligands, an MLR is fitted on that fold's training data, and the held-out
  ligand is predicted exactly once.
- **Total inner folds per seed:** 21 × 20 = 420.

Because RF ranking, `k` selection, imputation, scaling and fitting all happen without the
held-out ligand, the pooled outer out-of-fold (OOF) statistics are the primary estimate of
predictive reliability.

### Final full-data model

A separate inner LOOCV on all 21 ligands selects `k` for the final model. Descriptors are then
ranked on all 21 ligands, an MLR is fitted, and every external-test ligand is predicted.

### Repeated across seeds

The whole workflow is repeated for seven RF seeds: `1, 10, 21, 42, 100, 123, 2026`. These are a
**sensitivity analysis**, not seven independent datasets — they show how stable the descriptor
choice, coefficients and predictions are with respect to the random forest's randomness.

### Reported metrics

- **Q2 (LOOCV):** 1 − SS_res / SS_tot, computed on the pooled predictions
- **RMSE** and **MAE** in target units

---

## How to run

```bash
pip install pandas numpy scikit-learn matplotlib
```

Then open `r1_c3_nested_loocv_Test_Set_20.ipynb` and run the cells in order:

1. Settings cell — edit `TRAIN_FILE`, `TEST_FILE` and `OUT_DIR` if needed.
2. Data loading and modelling functions.
3. `main()` cell — runs the nested LOOCV, the final model, and the combined ranking.
4. Publication analysis module — reads the saved CSVs and writes figures/tables.
5. Final full-data MLR publication module — refits the seed-specific equations and writes
   parity, residual and coefficient figures.

The test-set size and ligand names are detected from the CSV; nothing assumes 20 test ligands.

---

## Outputs

### `r1_c3_nested_loocv_Test_Set_20/` — modelling results

| File | Contents |
| --- | --- |
| `nested_LOOCV_outer_predictions_by_seed.csv` | Outer OOF prediction for every training ligand, per seed |
| `nested_LOOCV_outer_fold_descriptor_selection.csv` | `k` and the selected descriptors for each outer fold |
| `nested_LOOCV_inner_metrics_by_outer_fold.csv` | Inner-LOOCV RMSE/MAE/Q2 for each `k`, per outer fold |
| `nested_LOOCV_inner_fold_predictions_detail.csv` | Every inner-fold prediction (large: 420 folds × 4 `k` per seed) |
| `nested_LOOCV_outer_fold_MLR_coefficients.csv` | Standardized coefficients of each outer-fold model |
| `nested_LOOCV_outer_metrics_by_seed.csv` | Pooled outer OOF Q2/RMSE/MAE per seed |
| `final_model_inner_LOOCV_metrics_by_seed.csv` | Final-model inner-LOOCV metrics for each `k` |
| `final_model_descriptor_count_and_selection.csv` | Final `k`, selected descriptors, intercept |
| `final_model_MLR_coefficients_by_seed.csv` | Final standardized coefficients with RF importances |
| `final_full_data_RF_rankings_by_seed.csv` | Full descriptor ranking per seed |
| `all_external_test_predictions_by_seed.csv` | Predicted `ΔΔG_Exp` for L22–L41, per seed |
| `all_external_test_ligand_predictions_and_ranks_by_seed.csv` | External predictions with ranks |
| `all_23_ligand_predicted_ranks_by_seed.csv` | Combined training + test ranking (41 ligands per seed; the `23` in the filename is a legacy label) |
| `combined_dataset_minimum_maximum_by_seed.csv` | Highest- and lowest-predicted ligand per seed |
| `nested_LOOCV_reporting_summary_by_seed.csv` | One row per seed: fold counts, mean inner Q2, final `k`, pooled outer metrics, mean coefficients |

### `.../publication_analysis/` — summary figures (Figure 1–9)

Nested-LOOCV parity, training OOF residuals, seed-wise outer metrics, outer-fold descriptor
selection frequency, final-model coefficient heatmap, RF importance stability, external-test
prediction stability, external-test rank heatmap, and final descriptor-count frequency.
Each figure is exported as PDF (vector), TIFF (600 dpi) and PNG (600 dpi).

### `.../final_MLR_publication/` — final-model figures and tables

- Figure A: apparent training parity per seed, with equation and fit metrics
- Figure B: nested outer-LOOCV parity per seed (the validation view)
- Figure C: training vs. inner-CV vs. outer-CV R² comparison
- Figure D: RMSE/MAE comparison across the three evaluation modes
- Figure E: standardized coefficient heatmap across seeds
- Figure F: training residuals
- Figure G: integrated three-way parity (apparent fit, inner CV, outer CV) per seed
- Tables: `final_MLR_equations_by_seed.csv`, `final_MLR_training_fit_metrics_by_seed.csv`,
  `final_MLR_metrics_comparison_by_seed.csv`, `nested_LOOCV_OOF_predictions_by_seed.csv`,
  `final_MLR_three_way_parity_metrics.csv`

---

## Interpretation notes

- **Training-fit metrics are descriptive, not performance.** R² and RMSE from the model fitted
  to all 21 ligands do not measure predictive ability. The nested outer-LOOCV figures are the
  honest estimate.
- **The seven seeds are not seven replicates of data.** Agreement across seeds shows stability
  with respect to RF randomness only; it does not add independent evidence.
- **Prediction sign convention matters.** Whether a high predicted `ΔΔG_Exp` means more syn or
  more anti character must be read from the sign convention of the experimental data before any
  ligand is called a "best" candidate. The notebook deliberately does not assume this.
- **Correlated descriptors.** RF importance ranks descriptors but does not decorrelate them, so
  selected descriptor sets across folds should be read as families of related electronic/steric
  effects rather than as uniquely identified causes.
- **Small data set.** With 21 training ligands and 61 candidate descriptors, LOOCV and repeated
  seeds are used to expose instability rather than to claim a precise model.

---

## Requirements

Python 3.9+ with `pandas`, `numpy`, `scikit-learn`, `matplotlib`.
