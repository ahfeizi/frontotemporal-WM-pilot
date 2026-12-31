"""cf1_global_null.py -- joint null for the number of cells with a surviving pair.

Replaces E_global_null.m, which took the first 5 and first 6 channels of the
montage instead of the region of interest. Here the pair values come from
results/battery_persubject.csv (s18_battery.m, correct channels).
Same rule as before: 5,000 sign patterns, one pattern for all cells; threshold =
95th percentile of max |t| over the 30 pairs of a cell. Seed 1.
Writes revision/channel_fix/results/cf1_global_null.csv / .md
"""
import pathlib
import numpy as np, pandas as pd
here = pathlib.Path(__file__).resolve().parent; repo = here.parents[1]; out = here / "results"
I = ["band", "measure", "decomposition", "reference"]
b = pd.read_csv(repo / "results" / "battery_persubject.csv")
w = b.pivot_table(index="subject", columns=I + ["pair", "condition"], values="value")
hi = w.xs("high", axis=1, level="condition"); lo = w.xs("low", axis=1, level="condition")
d = (hi - lo[hi.columns]); assert d.shape == (22, 1440) and not d.isna().any().any()
X = d.values; n = 22; ss = (X**2).sum(0); cell = d.columns.droplevel("pair")
cells = cell.unique(); idx = [np.flatnonzero(cell == c) for c in cells]; assert len(cells) == 48
def tval(S): m = S @ X / n; return m / np.sqrt((ss - n * m**2) / (n - 1) / n)
rng = np.random.default_rng(1); S = rng.choice((-1.0, 1.0), size=(5000, n))
T = np.abs(tval(S)); T0 = np.abs(tval(np.ones((1, n))))[0]
M = np.stack([T[:, i].max(1) for i in idx], 1); m0 = np.array([T0[i].max() for i in idx])
thr = np.quantile(M, .95, axis=0); cnt = (M > thr).sum(1); obs = int((m0 > thr).sum())
r = pd.DataFrame(list(cells), columns=I); r["maxt_obs"] = m0; r["fwer_thresh"] = thr; r["obs_pass"] = m0 > thr
r.to_csv(out / "cf1_global_null.csv", index=False)
L = ["# Joint null for the count of cells with a surviving pair (cf1_global_null.py)",
     "N = 22, 48 cells x 30 pairs, 5,000 sign patterns, seed 1, correct region of interest.",
     f"Observed cells passing: {obs}: " + "; ".join(" ".join(map(str, c)) for c, k in zip(cells, m0 > thr) if k),
     f"Cell thresholds: min {thr.min():.3f}, median {np.median(thr):.3f}, max {thr.max():.3f}",
     "P(count = 0..5): " + ", ".join(f"{(cnt == k).mean():.4f}" for k in range(6)),
     f"P(count >= 2) = {(cnt >= 2).mean():.4f} (old value from the wrong channels: 0.6142)",
     f"P(count >= {obs}) = {(cnt >= obs).mean():.4f}"]
(out / "cf1_global_null.md").write_text("\n".join(L) + "\n", encoding="utf8"); print("\n".join(L))
