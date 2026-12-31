# Detectable-coupling pilot, Dataset 2 (ds004117, N = 22)

Question: is "how much phase coupling would a given EEG pipeline have detected?" worth a paper?

## Status
| Stage | State |
|---|---|
| 0 Read the code | done, reported 2026-12 |
| Data rebuild | done 2026-12-30, both conditions met |
| 1 Same versus different trials | done 2026-12-31, at GATE 1 |
| 2 27 settings | set aside by the author on 2026-12-31, not run |

## Data
The preprocessed files of the original run were lost, so the pilot uses a new preprocessing run
(`rebuild/REBUILD_PLAN.md`). It is not identical to the original. Same 22 participants, no trial count
differs (`results/rebuild_compare.csv`); group contrasts old and new in `results/rebuild_group_check.txt`.

## Decision rule (fixed 2026-12-24, before any result)
Primary cell: dwPLI, Hilbert, average reference. Other cells are reported and do not decide.
1. Stop if kappa80 is reached in fewer than 9 of the 27 settings.
2. Otherwise fit log(kappa80) on log(amplitude), log(sin(lag)) and source pair over the reached settings;
   leave-one-setting-out prediction error.
   - median absolute error <= 10%: change shape (a formula or lookup table is enough)
   - > 10% and larger than the median half-width of the kappa80 intervals: go
   - anything else: inconclusive, the author decides
Settings that do not reach kappa80 are listed, not dropped silently.
**Branch that applies: none.** Stage 2 was not run, so the rule was never evaluated. The author set the separate paper
aside; this is not a "stop" under rule 1. The Stage 1 result goes into the existing manuscript instead.

## Stage 1
Base setting F3-T7, 90 deg, 0.5 x ROI amplitude; theta, Hilbert; average reference and CSD; PLV, dwPLI, ImC;
kappa 0, 0.1, 0.2, 0.25, 0.3, 0.4, 0.5, 0.7; 200 repetitions.
- Design A: both arms use the same good high-load trials.
- Design B: high- and low-load trials pooled and shuffled; the first nHigh get kappa, the other nLow kappa = 0.
- Both designs use the same source signals within a repetition, so A and B are compared on the same draws.

Commands (MATLAB), in this order:

    cd('C:\Users\Amirhossein\Desktop\Prof. Mulert\files\frontotemporal-wm-pilot\revision\sim_detect')
    sim_detect_stage1('check')
    sim_detect_stage1('run')
    sim_detect_stage1_report

Seeds: 20261030 + 1e6 x position in the manifest + 1e3 x repetition. Repetitions 1-100 have the seeds of
the saved curve. Bootstrap 20261230; choice of the 200 inference cells 20261231.

Choices fixed before the run:
- **Reproduction rule (rebuild condition 2).** Design A, repetitions 1-100, kappa 0, 0.25 and 0.5, all
  6 measure x reference cells: the 95% Newcombe interval for (new rate - saved rate) contains 0 in all
  18 comparisons. If not, stop and explain. The rule is lenient, because the seeds are shared;
  so the number of repetitions decided differently is reported as well.
- kappa80: linear interpolation at the first level reaching 80%, on the seven planned kappas.
  Interval: bootstrap over whole repetitions, 2,000 samples.

Deviations from the prompt:
- kappa = 0.25 added, only for the reproduction check (dwPLI is already at 100% at 0.5). Not used for kappa80.
- The data are a new preprocessing run (above).

Known before the run: 15 of 22 participants have fewer high- than low-load trials (3 have more), and PLV rises
as trials get fewer, so the PLV false-positive rate in Design B may differ from 5%.

Check (`results/stage1_check.md`): fast path equals direct computation to 1.21e-15 relative; kappa 0.1, 0.2,
0.3, 0.5 gives within-band magnitude coherence 0.1002, 0.1998, 0.2996, 0.4993 between the two sources.
Run: 4,400 repetitions in 5.45 h (console output).

Results (`results/stage1_kappa80.csv`, `stage1_reproduction.csv`, `STAGE1_REPORT.md`; recomputed from the saved
arrays in Python, same values, `stage1_recheck_python.txt`):
- Saved curve reproduced, 18 of 18; at most 2 of 100 repetitions decided differently in any comparison.
- dwPLI, average reference: kappa80 0.2768 [0.2706, 0.2830] with the same trials, 0.3300 [0.3077, 0.3448] with
  different trials; ratio 1.192 [1.116, 1.246].
- ImC, average reference, different trials: not reached; 43.5% at kappa 0.7.
- False positives at kappa 0: 3.0% to 6.0% (A), 3.0% to 5.5% (B). The feared PLV drift did not appear.
- Ranking of measures: unchanged with average reference; with CSD, ImC falls from first to second.

Found after the run, `results/stage1_grid_check.txt`: linear interpolation over steps of 0.1 has an error of its own.
Adding the level 0.25 moves kappa80 by 3% to 8% in the four cells that lie between 0.2 and 0.3 (dwPLI average A:
0.2768 to 0.2594), more than the bootstrap interval shows. The B/A ratio for dwPLI, average reference, is
1.19 to 1.27 depending on the method; its interval stays above 1.11 in all four. In Stage 2 this error would count
as prediction error and push the decision towards "go".

## Stage 2
Set aside, not run. If it is ever resumed: proposed at GATE 1, before any Stage 2 result, needs the author's yes: add kappa 0.15, 0.25 and 0.35,
and interpolate on the probit scale. The 10% limit and the rest of the decision rule stay as they are.
