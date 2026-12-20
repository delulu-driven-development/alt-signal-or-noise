# ML v2 experimental report

The 71 configurations share three repeats of five folds grouped by `amplicon_id`. Of 1,392 loci, 96 meet `noise_tumor >= 0.05`, including 58 short runs (3–5 bp). Inference uses reference sequence features only. E02 represents the compact baseline in this experiment.

## 1. Findings

Adding simulated flow features (`flow_index`, `flow_gap_before`, `flow_gap_after`, `prev_same_dist`, `next_same_dist`) and cumulative phasing (`up_phasing_bases`) to Compact9 raised short-run AP from 0.2339 to 0.2776 with LightGBM and 0.2779 with RBF SVR. Removing flow index and gap information in E41 versus E40 reduced short AP to 0.2071.

E61 used 15 features with tumor and blood targets inside training folds. Its short-run precision at 20 reached 60% (12 hits versus 5.38 expected for length alone). At 50 reviews it found 19 positives.

The first wave (E10–E20) expanded the feature set to 80 with 15 leaves. Overall AP fell to 0.62–0.63. Binary targets in E14 and E20 discarded variation in logit noise and short AUC fell to 0.703. L2 versus L1 in E21 and E02 improved short AP by 0.0135. Training with blood measurements helped in these experiments. Adding exact-flank targets in E16 hurt performance, possibly because the definitions differ.

## 2. Out-of-fold comparisons

| Model | ALL AUC | ALL AP | ALL H@50 | SHORT AUC | SHORT AP | SHORT H@20 | SHORT H@50 | Δ Short AP vs E02 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `E00_H1_length` | 0.8340 | 0.5582 | 41.23 | 0.7252 | 0.1511 | 5.38 | 13.44 | -0.0828 |
| `E02_base_compact` | 0.8485 | 0.6416 | 44 | 0.7493 | 0.2339 | 9 | 17 | +0.0000 |
| `E40_flow_tumor_l2` | 0.8359 | 0.6453 | 44 | 0.7283 | 0.2714 | 9 | 16 | +0.0375 |
| `E47_flow_mt_l2_nl6` | 0.8414 | 0.6457 | 45 | 0.7374 | 0.2776 | 9 | 15 | +0.0437 |
| `E56_cb_flow_mt` | 0.8403 | 0.6403 | 45 | 0.7357 | 0.2519 | 8 | 13 | +0.0180 |
| `E61_svr_slim_mt` | 0.8370 | 0.6523 | 44 | 0.7301 | 0.2779 | 12 | 19 | +0.0440 |
| `E78_stack5_nested` | 0.8434 | 0.6477 | 45 | 0.7408 | 0.2726 | 8 | 16 | +0.0387 |
| `E82_ens3_svrslim_lgb_cb` | 0.8397 | 0.6478 | 44 | 0.7347 | 0.2650 | 10 | 17 | +0.0311 |

## 3. Model selection

E82 remains the equal-weight ensemble of SVR, LightGBM and CatBoost. Equal weights avoid fitting additional parameters. Variance reduction on new panels remains untested. E61 leads the three reference models in observed AP and short-run Hits@20.

In 1,000 paired amplicon bootstrap resamples (`results/ml_v2/final_significance.tsv`), E61 gained 0.094 AP overall and 0.127 on short runs versus length (short 95% CI 0.058–0.208). E82 gained 0.090 and 0.114 respectively (short CI 0.047–0.197). Against E02, short AP gains of 0.031–0.044 and one to three extra hits at 20 have intervals that include zero.

## 4. Reproduction and outputs

```sh
.venv/bin/python -m src.ml_v2.exp_wave1          # Baselines + Wave 1 (18 runs)
.venv/bin/python -m src.ml_v2.exp_wave2          # Wave 2 ablations & non-tree families (20 runs)
.venv/bin/python -m src.ml_v2.exp_wave3          # Wave 3 flowgram physics & specialists (17 runs)
.venv/bin/python -m src.ml_v2.exp_wave4_ensemble # Wave 4 ensembles & nested stacking
.venv/bin/python -m src.ml_v2.exp_wave5_final    # Wave 5 final model, significance & figures
.venv/bin/python -m src.ml_v2.predict_v2 --bed data/OncoPanel_Hotspot_210_Designed.bed -o results/ml_v2/panel_predictions_v2.tsv
```

See the [executed notebook](notebooks/05_ml_v2_experiments.ipynb), [experiment log](results/ml_v2/experiment_log.tsv) and [OOF verification](results/final/oof_check.tsv). The figure series in `results/ml_v2/figures/` covers the experiment trajectory, precision–recall and budget curves, and ablations with Hits@20.

## 5. Limitations and paired comparison

Reusing folds across 71 configurations makes these comparisons exploratory. Intervals and nominal probabilities omit model selection and refitting. Use a new panel or nest the entire selection process to evaluate transfer. Only 58 short positives contribute to the target metric. The model prioritizes review and cannot certify a locus as stable.

The [5,000 paired amplicon resamples](results/final/paired_ap.tsv) give E61 minus E82 AP differences of +0.00445 overall (95% CI −0.01957 to +0.02965) and +0.01291 for short runs (−0.05185 to +0.08275). Both intervals allow either model to lead. Among 20 short-run reviews, E61 finds 12, E82 finds 10 and E02 finds 9.

## Split and statistical checks

E78 splits by amplicon before training base models. Within each of 15 outer splits, three inner folds provide predictions for fitting five nonnegative weights summing to one. Outer outcomes never enter weight fitting. E61 and E82 use different procedures.

The `p_*` columns in significance tables retain historical names. Values double the smaller bootstrap tail fraction around zero, counting ties. Each numerator and denominator receives one extra count. Values are capped at one, with a minimum of 2/1,001 for 1,000 repeats. These conditional summaries do not adjust for model search.

After correcting E78 relative to b9c23da, overall AP changed from 0.6478 to 0.6477, short AP from 0.2718 to 0.2726 and short Hits@20 from 9 to 8. The other 70 configurations matched the recorded AP and Hits@20 at log precision.
