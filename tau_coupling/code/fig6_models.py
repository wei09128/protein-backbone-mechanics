"""Fig. 5: matched residuals (protein - model) for 6 minimized and 4 thermal (300 K umbrella) models, alpha/beta/PPII.
Inputs: results/matched_<model>_summary.csv (D012-D017), results/umbrella/<model>/matched_md_<model>_summary.csv (D054-D056; OPC = fresh-start replaced set).
Stratum 'All (+/-5)'; intervals = 2,000 PDB-bootstrap percentile intervals."""
import os, pathlib, glob as _glob
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
_plugins = os.environ.get("CS_PLUGINS") or (os.environ["CS_WORKDIR"].rpartition("/claude-science-work/")[0] if os.environ.get("CS_WORKDIR") else os.environ.get("HOME", "")) + "/.claude/plugins/synced/*"
try:
    _helper_files = [f for g in ("", "~g*") for f in _glob.glob(_plugins + "/claude-science" + g + "/skills/sci-core-figure-style/kernel.py") if os.path.isfile(f) and os.access(f, os.R_OK) and (_plugins == os.environ.get("CS_PLUGINS") or os.name == "posix" and all(not s.st_mode & (0o22 if s.st_gid else 2) and s.st_uid in (0, os.getuid()) for s in map(os.stat, [f, *list(pathlib.Path(f).parents)[:8]])))]
    exec(pathlib.Path(max(_helper_files, key=os.path.getctime) if len({f.rpartition("/claude-science")[0] for f in _helper_files}) == 1 else "/helpers-not-found").read_text(encoding="utf-8"))
except OSError:
    print("figure helpers not loaded")
    apply_figure_style = lambda **k: None
    set_frame = panel_letter = goodness_arrow = lambda *a, **k: None
    panel_crops = lambda *a, **k: {}
    render_check = lambda *a, **k: dict.fromkeys(("overlaps", "outside", "cut", "small", "on_data"), ())

R = pathlib.Path(__file__).resolve().parent.parent / "results"
OUT = pathlib.Path(__file__).resolve().parent.parent / "paper" / "figures"
MIN = [("ff14sb_vac", "ff14SB, vacuum"), ("ff14sb_gbn2", "ff14SB, GBn2"), ("ff14sb_obc2", "ff14SB, OBC2"),
       ("ff19sb_vac", "ff19SB, vacuum"), ("ff19sb_gbn2", "ff19SB, GBn2"), ("c36m_vac", "CHARMM36, vacuum")]
MD = [("ff14sb_vac", "ff14SB, vacuum"), ("ff14sb_gbn2", "ff14SB, GBn2"), ("ff14sb_tip3p", "ff14SB, TIP3P water"),
      ("ff19sb_opc_repl", "ff19SB, OPC water")]
rows = []
for key, lab in MIN:
    d = pd.read_csv(R / f"matched_{key}_summary.csv"); d = d[d.stratum == "All (+/-5)"]
    for r in d.itertuples(): rows.append(("Minimized", lab, r.region, r.residual, r.lo, r.hi))
for key, lab in MD:
    d = pd.read_csv(R / "umbrella" / key / f"matched_md_{key}_summary.csv"); d = d[d.stratum == "All (+/-5)"]
    for r in d.itertuples(): rows.append(("300 K MD", lab, r.region, r.residual, r.lo, r.hi))
D = pd.DataFrame(rows, columns=["kind", "model", "region", "res", "lo", "hi"])
assert len(D) == 30, len(D)
excl = D.assign(ex=(D.hi < 0) | (D.lo > 0)).groupby("region").ex.agg(["sum", "size"])
print(excl)
titles = {}
for reg, name in (("alpha", "α"), ("beta", "β"), ("ppii", "PPII")):
    s, n = excl.loc[reg]
    titles[reg] = f"{name}: gap in all {n} models" if s == n else (f"{name}: unresolved in all {n}" if s == 0 else f"{name}: gap in {s} of {n}")
print(titles)

apply_figure_style(sizes=(9, 8, 7))
COL = {"Minimized": "#3b5b92", "300 K MD": "#d07a1e"}
MK = {"Minimized": "o", "300 K MD": "D"}
labels = [m for _, m in MIN] + [m for _, m in MD]
kinds = ["Minimized"] * 6 + ["300 K MD"] * 4
ypos = np.array(list(range(10, 4, -1)) + [3, 2, 1, 0], float)   # gap between groups
fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.1), sharey=True, gridspec_kw={"wspace": 0.16})
xmin, xmax = D.lo.min(), D.hi.max(); pad = 0.02 * (xmax - xmin)
for ax, reg, L in zip(axes, ("alpha", "beta", "ppii"), "abc"):
    sub = D[D.region == reg]
    for y, (lab, kind) in zip(ypos, zip(labels, kinds)):
        r = sub[(sub.model == lab) & (sub.kind == kind)].iloc[0]
        ax.plot([r.lo, r.hi], [y, y], color=COL[kind], lw=1.4, solid_capstyle="butt")
        ax.plot(r.res, y, MK[kind], color=COL[kind], ms=4.5 if kind == "Minimized" else 4.2, mec="white", mew=0.5, zorder=3)
    ax.axvline(0, color="0.55", lw=0.8, ls=(0, (3, 2)), zorder=0)
    ax.set_xlim(xmin - pad, xmax + pad)
    ax.set_title(titles[reg])
    ax.margins(y=0.04)
    panel_letter(ax, L, dx=-0.13 if L != "a" else -0.62, dy=1.03, case="upper")
axes[0].set_yticks(ypos); axes[0].set_yticklabels(labels)
for ax in axes[1:]: ax.tick_params(axis="y", length=0)
for t, kind in zip(axes[0].get_yticklabels(), kinds): t.set_color(COL[kind])
axes[0].text(-0.62, 10.6, "Minimized", transform=axes[0].get_yaxis_transform(), color=COL["Minimized"], fontsize=8, fontweight="bold", va="bottom")
axes[0].text(-0.62, 3.6, "300 K MD", transform=axes[0].get_yaxis_transform(), color=COL["300 K MD"], fontsize=8, fontweight="bold", va="bottom")
axes[0].set_ylim(-0.7, 11.6)
fig.supxlabel("Matched residual, protein − model (°)", fontsize=9, y=-0.02)
OUT.mkdir(parents=True, exist_ok=True)
fn = OUT / "Figure5_models.png"
fig.savefig(fn)
D.to_csv(OUT / "Figure5_source_data.csv", index=False)

from PIL import Image
scratch = pathlib.Path("/tmp/fig5check"); scratch.mkdir(exist_ok=True)
final_w, min_pt = 7.2, 7
found = render_check(fig, final_width_in=final_w, min_pt=min_pt)
findings = {k: v for k, v in found.items() if v}
saved_dpi = round(Image.open(fn).info.get("dpi", (0,))[0], 1) or 400
saved_w = round(Image.open(fn).size[0] / saved_dpi, 2)
print(f"layout check: {saved_w} in wide (target {final_w} in);", f"found {findings}" if findings else "not checked" if () in found.values() else "nothing found")
for stale in (*scratch.glob("whole.png"), *scratch.glob("crop_*.png")): stale.unlink(missing_ok=True)
im = Image.open(fn); w = round(final_w * 100)
im.resize((w, round(im.height * w / im.width))).save(scratch / "whole.png")
for letter, box in panel_crops(fig, dpi=saved_dpi).items():
    Image.open(fn).crop(box).save(scratch / f"crop_{letter}.png")
print("crops:", sorted(p.name for p in scratch.glob("*.png")))
