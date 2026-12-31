# Superseded files in revision/

Six scripts released in v1.3.0 and v1.4.0 selected the wrong channels. A logical mask over the
region-of-interest list was used to index the montage, so the scripts took the first channels of the
recording (FP1, FPZ, FP2, AF7, AF3, AFZ) instead of the frontal and temporal channels of the region
of interest. The files are kept so that the correction can be followed. **Do not use their values.**

| Superseded files | Replaced by |
|---|---|
| `A_trial_equalisation.*`, `A_ppc_only.m`, `A_recover_missing_outputs.m`, `A_ppc_full_trials.csv` | `channel_fix/results/cf3_trial_equalisation.csv` (pairwise phase consistency was not repeated) |
| `C_save_roi_per_participant.*`, `roi_per_participant.csv`, `C_bootstrap_beta.csv`, and the two "Bootstrap" lines of `C_multiverse_summary.md` | `channel_fix/results/cf4_rebuild_battery.csv` for region-level values; the bootstrap was not repeated |
| `E_global_null.*`, `E_global_null_dist.csv` | `channel_fix/results/cf1_global_null.*` |
| `H_wavelet_cycles.*` | `channel_fix/results/cf3_wavelet_cycles.csv` |
| `I_estimator_crosscheck.*` | `channel_fix/results/cf2_crosscheck.csv` |

Not affected: the main battery (`s18_battery.m`, `results/battery_persubject.csv`,
`results/unified_contrasts_ds004117.csv`), `C_forest_data.csv`, and the injection analyses in
`sim/` and `sim_detect/`.
