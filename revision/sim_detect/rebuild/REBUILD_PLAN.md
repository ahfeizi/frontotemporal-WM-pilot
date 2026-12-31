# Rebuild of ds004117 derivatives/ftc (planned 2026-12-29)

Needed because the raw recordings, `derivatives/ftc` and `derivatives/eeglab` are gone from D:.

| Step | Run | Stops if |
|---|---|---|
| 1 | `python r0_restore_raw.py` (5.80 GiB, resumable) | any file fails its MD5 |
| 2 | MATLAB: `r1_preprocess(4)` (sub-001 only, prints projected time) | run order differs from `results/manifest.csv`, or a drive is short of space |
| 3 | MATLAB: `s02_epoch; s03_connectivity`, then `python r2_compare.py --partial` | result is DIFFERENT |
| 4 | MATLAB: `r1_preprocess` (remaining runs, resumable) | |
| 5 | MATLAB: `s02_epoch; s03_connectivity`, then `python r2_compare.py` | result is DIFFERENT |
| 6 | Copy `ftc` to E:, then delete `E:\ds004117_eeglab_import` | |

**Why the old files should come back.** The random steps reset their own seed for every run:
`clean_channels.m` (`reset_rng` defaults to true, line 68), `runica.m` (line 803), ICLabel's
`eeg_rpsd.m` (`rng('default')`). `r1_preprocess.m` runs the `s01_preprocess.m` steps unchanged.

**Attempt 1, sub-001, 2026-12-29: DIFFERENT, run in double precision.** Trial counts equal;
largest absolute difference PLV 0.0012, dwPLI 0.0014 (`rebuild_compare_partial.csv` of that attempt).
The original run used single precision: `option_single` was set to 0 on 2026-09-03 for Pilot 3 (MATLAB
history), after the original 19.0 h run of 2026-06-27/28; and the old ftc folder (3.79 GiB) was 1.03 times
the raw data as float32 at 250 Hz, against 2.03 times for the attempt-1 files.
`r1_preprocess.m` now refuses to run unless `option_single = 1`. Set it back to 0 afterwards for Pilot 3.
Attempt 1 is kept as `derivatives/ftc_double_sub001`.

**Attempt 2, sub-001, 2026-12-29, single precision: also DIFFERENT.** So precision alone was not the
cause. Numbers: `../results/rebuild_sub001_three_versions.txt`.
- For PLV and dwPLI the two attempts differ from each other as much as either differs from the original.
- Rounding alone changed the number of ICA components kept in run 1 (51 against 50), because some
  components sit close to the 0.8 ICLabel cut-off.
- No EEGLAB core, clean_rawdata, ICLabel, firfilt or EEG-BIDS file on disk is newer than the original run.
- Working conclusion: the original files cannot be recovered exactly. NOT proven: a repeat of one run in
  the same precision has not been done, and frontal-midline power is further from the original than the
  two attempts are from each other.

**Acceptance rule proposed 2026-12-29, before the full rebuild (the author ran the rebuild after reading it).** Treat the
rebuild as a new preprocessing run, and use it for the pilot only if
1. the same 22 participants are included (at least 5 good trials per load), and
2. Design A with the saved seeds agrees with `sim_inject_curve.csv` within Monte Carlo error at
   kappa = 0, 0.25 and 0.5. (0.25 is added: at 0.5 dwPLI is already at 100%, so it tests little.)
`r2_compare.py` is then descriptive: trial counts and d_z, old against new.

**Full rebuild finished (checked 2026-12-30 or later): 85 of 85 runs, 22 participants.**
- Condition 1: MET. Same 22 participants, no trial count differs, smallest cell has 9 trials.
- Not identical to the original, as expected (`../results/rebuild_compare.md`).
- Group contrasts old against new: `../results/rebuild_group_check.txt`.
- Condition 2: MET in Stage 1, 18 of 18 comparisons (`../results/stage1_reproduction.csv`).

**Space (2026-12-29).** D: 14.4 GiB free. It must take raw 5.80 + ftc about 3.8 GiB. EEGLAB's import copy
(about 5.6 GiB) goes to E:, set by `import_dir` in `r1_preprocess.m`.
