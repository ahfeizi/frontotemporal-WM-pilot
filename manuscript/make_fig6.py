"""Figure 6: detection curves, same trials against different trials.

Reads revision/sim_detect/results/stage1_curve.csv; writes Figure_6.pdf and Figure_6.tif
to the current directory.   python manuscript/make_fig6.py"""
from pathlib import Path
import pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
S1 = HERE.parent / "revision/sim_detect/results"
d = pd.read_csv(S1 / "stage1_curve.csv")
d = d[d.kappa.round(3) != 0.25]            # .25 was run for the reproduction check only
assert len(d) == 2 * 2 * 3 * 7 and (d.n_rep == 200).all()
COL = {"PLV": "#2a78d6", "dwPLI": "#eb6834", "ImC": "#1baf7a"}      # as in Figs. 1, 4 and 5
MRK = {"PLV": "o", "dwPLI": "s", "ImC": "^"}
INK, MUTED, GRID = "#1f1f1e", "#6b6a64", "#e4e3df"
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.edgecolor": MUTED, "axes.labelcolor": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "pdf.fonttype": 42})
fig, axes = plt.subplots(2, 3, figsize=(7.0, 4.5), sharex=True, sharey=True)
for i, (ref, rname) in enumerate([("average", "Average reference"), ("csd", "Surface Laplacian")]):
    for j, m in enumerate(["dwPLI", "PLV", "ImC"]):
        ax = axes[i, j]
        ax.axhspan(0, 5, color=GRID, lw=0, zorder=0)
        ax.axhline(80, color=MUTED, lw=.8, ls=(0, (2, 2)), zorder=1)
        ax.grid(color=GRID, lw=.5, zorder=0)
        for des, ls, face in [("A_same_trials", (0, (4, 2)), "white"), ("B_different_trials", "-", COL[m])]:
            g = d[(d.design == des) & (d.reference == ref) & (d.measure == m)].sort_values("kappa")
            y = 100 * g.p_detect
            ax.errorbar(g.kappa, y, yerr=[y - 100 * g.wilson_lo, 100 * g.wilson_hi - y], fmt="none", ecolor=COL[m],
                        elinewidth=1, alpha=.6, zorder=2)
            ax.plot(g.kappa, y, ls=ls, color=COL[m], lw=1.6, marker=MRK[m], ms=5, mfc=face, mec=COL[m], zorder=3)
        ax.set_title(f"{'ABCDEF'[3 * i + j]}  {m}, {rname[0].lower() + rname[1:]}", loc="left", fontsize=8.5, color=INK, fontweight="bold")
        ax.set(xlim=(-.02, .72), ylim=(-3, 104), yticks=[0, 25, 50, 80, 100])
        ax.set_xticks([0, .1, .2, .3, .4, .5, .7], ["0", ".1", ".2", ".3", ".4", ".5", ".7"])
        if j == 0: ax.set_ylabel("Detection rate (%)")
        if i == 1: ax.set_xlabel("Injected coupling strength κ")
h = [plt.Line2D([], [], color=INK, lw=1.6, marker="o", ms=5, label="Different trials in the two conditions"),
     plt.Line2D([], [], color=INK, lw=1.6, ls=(0, (4, 2)), marker="o", ms=5, mfc="white", label="Same trials in both conditions"),
     plt.Line2D([], [], color=MUTED, lw=.8, ls=(0, (2, 2)), label="80% detection"),
     plt.Rectangle((0, 0), 1, 1, color=GRID, label="Nominal 5%")]
fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=7.5)
fig.tight_layout(rect=(0, .05, 1, 1))
fig.savefig(Path.cwd() / "Figure_6.pdf")
fig.savefig(Path.cwd() / "Figure_6.tif", dpi=600, pil_kwargs={"compression": "tiff_lzw"})
