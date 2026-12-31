"""r2_compare.py -- does the rebuilt ftc reproduce the original results?

Compares s03_connectivity's new conn_results.csv (in derivatives/ftc) with the
saved results/conn_results.csv: trial counts, theta/beta PLV and dwPLI per
participant and load, frontal-midline power, and the high-low d_z. Changes nothing else;
writes results/rebuild_compare.csv and rebuild_compare.md under sim_detect.

IDENTICAL : same rows, equal trial counts, every value within 1e-6 (relative)
DIFFERENT : anything else -- the rebuilt data are then a new preprocessing run

    python r2_compare.py
    python r2_compare.py --partial    only the participants rebuilt so far
"""
import argparse, pathlib, sys
import numpy as np
import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
NEW = r"D:\DataSets\Sternberg Working Memory Dataset\ds004117\derivatives\ftc\conn_results.csv"
IDX, VALS, TOL = ["subject", "load", "band"], ["plv", "dwpli", "fm_power"], 1e-6


def dz(df, band, col):
    w = df[df.band == band].pivot(index="subject", columns="load", values=col).dropna()
    d = w["high"] - w["low"]
    return d.mean() / d.std(ddof=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--old", default=REPO / "results" / "conn_results.csv")
    ap.add_argument("--new", default=NEW)
    ap.add_argument("--out", default=HERE.parent / "results")
    ap.add_argument("--partial", action="store_true")
    a = ap.parse_args()
    old, new = pd.read_csv(a.old), pd.read_csv(a.new)
    if a.partial:
        old = old[old.subject.isin(new.subject)]
        print("PARTIAL check:", ", ".join(sorted(new.subject.unique())))
    m = old.merge(new, on=IDX, how="outer", suffixes=("_old", "_new"), indicator=True)
    both = m._merge == "both"
    m["same_trials"] = both & (m.ntrials_old == m.ntrials_new)
    for v in VALS:
        m[v + "_absdiff"] = (m[v + "_new"] - m[v + "_old"]).abs()
        m[v + "_reldiff"] = (m[v + "_new"] - m[v + "_old"]).abs() / m[v + "_old"].abs()
    worst = m[[v + "_reldiff" for v in VALS]].max(axis=1, skipna=False)
    m["match"] = m.same_trials & (worst <= TOL)
    m = m.rename(columns={"_merge": "present_in"})
    m["present_in"] = m.present_in.astype(str).replace({"left_only": "old", "right_only": "new"})
    out = pathlib.Path(a.out); out.mkdir(parents=True, exist_ok=True)

    bad = m[~m.match]
    verdict = "IDENTICAL" if bad.empty else "DIFFERENT"
    name = "rebuild_compare_partial" if a.partial else "rebuild_compare"
    L = ["# Rebuilt ftc versus the original results" + (" (partial)" if a.partial else ""), f"**{verdict}** (tolerance {TOL:g} relative).",
         f"- rows compared: {both.sum()}; only in old: {(m.present_in == 'old').sum()}; only in new: {(m.present_in == 'new').sum()}",
         f"- rows with different trial counts: {(both & ~m.same_trials).sum()}",
         f"- largest relative difference: " + ", ".join(f"{v} {m[v + '_reldiff'].max():.3g}" for v in VALS),
         "- largest absolute difference: " + ", ".join(f"{v} {m[v + '_absdiff'].max():.3g}" for v in VALS),
         "- participants not matching: " + (", ".join(sorted(bad.subject.unique())) or "none")]
    group = new.subject.nunique() >= 3          # d_z needs several participants
    if group:
        L += ["", "| band | measure | dz old | dz new |", "|---|---|---|---|"]
    for band in ("theta", "beta") if group else ():
        for col in ("plv", "dwpli"):
            L.append(f"| {band} | {col} | {dz(old, band, col):+.4f} | {dz(new, band, col):+.4f} |")
    m.to_csv(out / f"{name}.csv", index=False)
    (out / f"{name}.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    return 0 if bad.empty else 1


if __name__ == "__main__":
    sys.exit(main())
