"""cf3_summary.py -- summary of cf2_rerun.m (Dataset 2 sensitivity analyses, correct channels).

Statistics from util_contrast_stats (jzs_bf10; contrast_stats for the wavelet table).
Writes cf3_trial_equalisation.csv, cf3_wavelet_cycles.csv, cf3_summary.md in results/.
"""
import pathlib, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
HERE = pathlib.Path(__file__).resolve().parent; REPO = HERE.parents[1]; OUT = HERE / "results"
sys.path.insert(0, str(REPO / "python"))
from util_contrast_stats import jzs_bf10, contrast_stats
I = ["band", "measure", "decomposition", "reference"]

def main():
    d = pd.read_csv(OUT / "cf2_contrasts.csv"); L = ["# Dataset 2 sensitivity analyses on the correct channels (cf3_summary.py)"]
    q = d[d.analysis == "equalise"]; n = q.subject.nunique(); assert n == 22 and not q.value.isna().any()
    g = q.groupby(I + ["rep"]).value; s = pd.DataFrame({"dz": g.mean() / g.std(ddof=1), "k": g.size()}); assert (s.k == n).all()
    s["bf01"] = [1.0 / jzs_bf10(z * np.sqrt(n), n) for z in s.dz]
    full = s.xs(0, level="rep"); sub = s.drop(index=0, level="rep").groupby(level=I)
    e = pd.DataFrame({"n_reps": sub.size(), "median_dz": sub.dz.median(), "lo": sub.dz.quantile(.025), "hi": sub.dz.quantile(.975),
                      "median_bf01": sub.bf01.median(), "dz_all_trials": full.dz})
    b = pd.read_csv(REPO / "results" / "battery_persubject.csv").groupby(["subject", "condition"] + I)["value"].mean().unstack("condition")
    b = (b.high - b.low).groupby(level=I); e["dz_battery"] = b.mean() / b.std(ddof=1)
    e["interval_contains_all_trials"] = (e.lo <= e.dz_all_trials) & (e.dz_all_trials <= e.hi)
    e.reset_index().to_csv(OUT / "cf3_trial_equalisation.csv", index=False)
    x = (e.dz_all_trials - e.dz_battery).abs()
    L.append(f"- all-trial d_z against the original battery, 48 cells: largest difference {x.max():.3f} ({' '.join(x.idxmax())}), correlation {np.corrcoef(e.dz_all_trials, e.dz_battery)[0,1]:.3f}")
    for nm, t in (("all 48 cells", e), ("theta, low beta, high beta (36 cells)", e.drop(index="beta", level="band"))):
        L.append(f"- equalised, {nm}: median d_z {t.median_dz.min():.3f} to {t.median_dz.max():.3f}, median BF01 {t.median_bf01.min():.2f} to {t.median_bf01.max():.2f}; interval excludes the all-trial value in {int((~t.interval_contains_all_trials).sum())}")
    for m in ("dwPLI", "PLV", "ImC"):
        r = e.loc[("theta", m, "hilbert", "average")]; L.append(f"- theta {m}, Hilbert, average: all trials {r.dz_all_trials:.3f}, equalised {r.median_dz:.3f} [{r.lo:.3f}, {r.hi:.3f}], BF01 {r.median_bf01:.2f}")
    c = d[d.analysis == "cycles"]; keys, xs = zip(*[(k, v.value.values) for k, v in c.groupby(["band", "measure", "reference", "n_cycles"])])
    with ProcessPoolExecutor(3) as ex: st = list(ex.map(contrast_stats, xs))
    w = pd.concat([pd.DataFrame(list(keys), columns=["band", "measure", "reference", "n_cycles"]), pd.DataFrame(st)], axis=1)
    w.to_csv(OUT / "cf3_wavelet_cycles.csv", index=False); r = w.groupby(["band", "measure", "reference"]).dz.agg(lambda v: v.max() - v.min())
    L.append(f"- wavelet cycles 4/5/7, 36 rows: d_z {w.dz.min():.3f} to {w.dz.max():.3f}; exact p < .05 in {int((w.p_perm < .05).sum())}; largest d_z range over cycles {r.max():.3f} ({' '.join(r.idxmax())}); BF01 {w.bf01.min():.2f} to {w.bf01.max():.2f}")
    k = pd.read_csv(OUT / "cf2_crosscheck.csv"); k["d"] = (k.battery - k.reference_value).abs()
    for m, v in k.groupby("measure"): L.append(f"- cross-check {m} ({v.method.iloc[0]}): largest absolute difference {v.d.max():.3g}, {len(v)} values")
    (OUT / "cf3_summary.md").write_text("\n".join(L) + "\n", encoding="utf8"); print("\n".join(L))

if __name__ == "__main__":
    main()
