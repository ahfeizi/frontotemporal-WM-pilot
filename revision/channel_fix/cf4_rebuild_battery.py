"""Region-level battery on the repeated preprocessing, against the original battery.

All-trial contrasts (rep 0 of cf2_contrasts.csv) against results/battery_persubject.csv.
Writes results/cf4_rebuild_battery.csv (48 cells) and results/cf4_rebuild_battery.md.
p values: exact sign-flip; Holm over the parametric p of the 48 cells, as in the manuscript.
"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "python"))
from util_contrast_stats import contrast_stats

I = ["band", "measure", "decomposition", "reference"]
b = pd.read_csv(REPO / "results/battery_persubject.csv")
b = b.groupby(["subject", "condition"] + I)["value"].mean().unstack("condition")
old = (b["high"] - b["low"]).rename("old").reset_index()
c = pd.read_csv(HERE / "results/cf2_contrasts.csv")
new = c[(c.analysis == "equalise") & (c.rep == 0)][["subject"] + I + ["value"]].rename(columns={"value": "new"})
old["subject"], new["subject"] = (s.astype(str).str.replace("sub-", "").astype(int) for s in (old.subject, new.subject))
m = old.merge(new, on=["subject"] + I, validate="1:1")
assert len(m) == 48 * 22 and m.notna().all().all()

rows = []
for k, g in m.groupby(I):
    o, n = contrast_stats(g.old), contrast_stats(g.new)
    d = (g.new - g.old).to_numpy()
    j = int(np.argmax(np.abs(d)))
    rest = np.delete(g.new.to_numpy(), j)
    rows.append(dict(zip(I, k)) | dict(
        dz_old=o["dz"], dz_new=n["dz"], change=n["dz"] - o["dz"], p_old=o["p"], p_new=n["p"],
        p_perm_old=o["p_perm"], p_perm_new=n["p_perm"], bf01_old=o["bf01"], bf01_new=n["bf01"],
        r=np.corrcoef(g.old, g.new)[0, 1], sd_change_over_sd=d.std(ddof=1) / g.old.std(ddof=1),
        most_changed_subject=int(g.subject.iloc[j]), dz_new_without_it=rest.mean() / rest.std(ddof=1)))
t = pd.DataFrame(rows)
for w in ("old", "new"):
    p = t[f"p_{w}"].to_numpy(); o = np.argsort(p); h = np.empty(48)
    h[o] = np.minimum(1, np.maximum.accumulate(p[o] * (48 - np.arange(48))))
    t[f"p_holm_{w}"] = h
t.to_csv(HERE / "results/cf4_rebuild_battery.csv", index=False)

L = ["# Region-level battery, original against repeated preprocessing (cf4_rebuild_battery.py)",
     f"- |change in d_z| over 48 cells: median {t.change.abs().median():.3f}, max {t.change.abs().max():.3f}; "
     f"above 0.213 (1/sqrt(22)) in {(t.change.abs() > 22**-.5).sum()}; sign differs in {(np.sign(t.dz_old) != np.sign(t.dz_new)).sum()}",
     f"- smallest Holm p: original {t.p_holm_old.min():.3f}, repeat {t.p_holm_new.min():.3f}; "
     f"exact p < .05: original {(t.p_perm_old < .05).sum()}, repeat {(t.p_perm_new < .05).sum()}",
     f"- BF01 range: original {t.bf01_old.min():.2f} to {t.bf01_old.max():.2f}, repeat {t.bf01_new.min():.2f} to {t.bf01_new.max():.2f}"]
for ref, g in t.groupby("reference"):
    L.append(f"- {ref}: |change| median {g.change.abs().median():.3f}, max {g.change.abs().max():.3f}")
for band, g in t.groupby("band"):
    L.append(f"- {band}: |change| max {g.change.abs().max():.3f}; SD of d_z over 12 pipelines {g.dz_old.std(ddof=1):.3f} -> "
             f"{g.dz_new.std(ddof=1):.3f} (ratio {g.dz_old.std(ddof=1)*22**.5:.2f} -> {g.dz_new.std(ddof=1)*22**.5:.2f}); "
             f"d_z {g.dz_old.min():.3f} to {g.dz_old.max():.3f} -> {g.dz_new.min():.3f} to {g.dz_new.max():.3f}; "
             f"BF01 {g.bf01_old.min():.2f} to {g.bf01_old.max():.2f} -> {g.bf01_new.min():.2f} to {g.bf01_new.max():.2f}")
(HERE / "results/cf4_rebuild_battery.md").write_text("\n".join(L) + "\n", encoding="utf-8")
print("\n".join(L))
