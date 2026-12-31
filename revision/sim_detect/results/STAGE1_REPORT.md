# Stage 1 report (sim_detect_stage1_report.m)
F3-T7, 90 deg, 0.5 x ROI amplitude, N = 22, 200 repetitions, Hilbert, theta.
- saved curve: **REPRODUCED** (same seeds 18 of 18; new seeds 18 of 18, information only)
- A_same_trials, average: PLV 0.4000 [0.3883, 0.4245], FP 6.0%; dwPLI 0.2768 [0.2706, 0.2830], FP 5.5%; ImC 0.6382 [0.6042, 0.6714], FP 4.5%; 
- A_same_trials, csd: PLV 0.2562 [0.2480, 0.2620], FP 3.5%; dwPLI 0.1880 [0.1834, 0.1932], FP 3.0%; ImC 0.1790 [0.1719, 0.1865], FP 3.5%; 
- B_different_trials, average: PLV 0.4736 [0.4622, 0.4848], FP 4.0%; dwPLI 0.3300 [0.3077, 0.3448], FP 3.5%; ImC not reached [not reached, not reached], FP 4.5%; 
- B_different_trials, csd: PLV 0.2686 [0.2624, 0.2741], FP 3.0%; dwPLI 0.1979 [0.1913, 0.2167], FP 4.0%; ImC 0.2429 [0.2255, 0.2556], FP 5.5%; 
- ranking, average: unchanged (A: dwPLI < PLV < ImC; B: dwPLI < PLV < ImC (not reached: ImC)); same in A and B in 100% of bootstrap samples
- ranking, csd: CHANGED (A: ImC < dwPLI < PLV; B: dwPLI < ImC < PLV); same in A and B in 2% of bootstrap samples
- dwPLI, average reference: kappa80 in B / kappa80 in A = 1.192 [1.116, 1.246]
- t test and existing module agree in 200 of 200 random cells; largest t-test p difference 1.8e-13
Files: stage1_curve.csv, stage1_kappa80.csv, stage1_reproduction.csv, stage1_inference_check.csv, stage1_cells.csv
