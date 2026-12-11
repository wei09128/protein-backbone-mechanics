"""Fig. 2 = submitted Fig. 1 (extracted from the submitted docx, unchanged) + new panel I (R2.1):
share of held-out test residues vs share of held-out gain by training-density quartile of 10-deg bins.
Input: results/r21_bins_with_local.csv (D031). Panel I is drawn at the submitted figure's 240 dpi and pasted into its empty bottom-right cell."""
import pathlib, sys, zipfile, io
import pandas as pd, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
T = pathlib.Path(__file__).resolve().parent.parent
d = pd.read_csv(T / "results/r21_bins_with_local.csv")
d["q"] = pd.qcut(d.log_density, 4, labels=False)
g = d.assign(tot=d.gain * d.n_test).groupby("q").agg(res=("n_test", "sum"), tot=("tot", "sum"))
res_sh = g.res / g.res.sum() * 100; gain_sh = g.tot / g.tot.sum() * 100
print(pd.DataFrame({"residues_%": res_sh.round(2), "gain_%": gain_sh.round(2)}))
with zipfile.ZipFile(T / "paper/submitted/PBM_matched_grid_submitted.docx") as z:
    base = Image.open(io.BytesIO(z.read("word/media/image1.png"))).convert("RGB")
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(3.55, 3.75), dpi=240)
x = np.arange(4); w = 0.38
ax.bar(x - w/2, res_sh, w, color="#b0b0b0", label="Test residues")
ax.bar(x + w/2, gain_sh, w, color="#1f77b4", label="Held-out gain")
ax.text(x[0] + w/2, gain_sh.iloc[0] + 1.5, f"{gain_sh.iloc[0]:.1f}%", ha="center", fontsize=8)
ax.text(x[0] - w/2, res_sh.iloc[0] + 1.5, f"{res_sh.iloc[0]:.1f}%", ha="center", fontsize=8, color="0.35")
ax.set_xticks(x); ax.set_xticklabels(["Sparsest", "2", "3", "Densest"], fontsize=9)
ax.set_xlabel("Training-density quartile of 10° bins", fontsize=9.5)
ax.set_ylabel("Share of total (%)", fontsize=9.5); ax.tick_params(labelsize=9)
ax.set_ylim(0, 92); ax.legend(frameon=False, fontsize=9, loc="upper left")
ax.set_title("I  Gain at sparse margins", loc="left", fontweight="bold", fontsize=10.5, pad=10)
fig.tight_layout(pad=0.4)
buf = io.BytesIO(); fig.savefig(buf, dpi=240, facecolor="white"); buf.seek(0)
pan = Image.open(buf).convert("RGB")
# empty cell of the submitted figure: right of panel H, below panel F (pixel box found by inspection, all white)
x0, y0, x1, y1 = 2140, 2470, 3060, 3360
cell = np.asarray(base.crop((x0, y0, x1, y1)))
assert (cell > 245).all(), "target cell is not empty"
pan.thumbnail((x1 - x0, y1 - y0))
base.paste(pan, (x0 + (x1 - x0 - pan.width) // 2, y0 + (y1 - y0 - pan.height) // 2))
out = T / "paper/figures/Figure2_atlas_prediction.png"
base.save(out, dpi=(240, 240)); print(out.name, base.size)
