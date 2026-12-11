"""Fig. 2 rebuilt from the submitted Fig. 1 (docx image, 240 dpi) per Wei 10 Dec: panel A (schematic, now in Fig. 1) and
D2 (joint fit) removed, panel E cropped to its populated x-range, new panel I (R2.1) drawn from D031; panels relettered.
Crop boxes are in pixels of the submitted image, taken below each original title so that new titles can be set."""
import pathlib, zipfile, io
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image, ImageDraw, ImageFont
T = pathlib.Path(__file__).resolve().parent.parent
with zipfile.ZipFile(T / "paper/submitted/PBM_matched_grid_submitted.docx") as z:
    src = Image.open(io.BytesIO(z.read("word/media/image1.png"))).convert("RGB")
k = src.width / 1809.0          # crop boxes measured on a 1809-px-wide view
def crop(x0, y0, x1, y1): return src.crop(tuple(int(round(v * k)) for v in (x0, y0, x1, y1)))
P = {"B": crop(680, 40, 1190, 420), "C": crop(1215, 42, 1809, 475), "D1": crop(0, 527, 600, 960),
     "D3": crop(1215, 527, 1809, 960), "E": crop(0, 1003, 845, 1445), "F": crop(1205, 1003, 1809, 1445),
     "G": crop(0, 1485, 595, 1985), "H": crop(595, 1485, 1185, 1985)}
# panel I
d = pd.read_csv(T / "results/r21_bins_with_local.csv"); d["q"] = pd.qcut(d.log_density, 4, labels=False)
g = d.assign(tot=d.gain * d.n_test).groupby("q").agg(res=("n_test", "sum"), tot=("tot", "sum"))
rs = g.res / g.res.sum() * 100; gs = g.tot / g.tot.sum() * 100
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(figsize=(4.3, 3.6), dpi=240)
x = np.arange(4); w = 0.38
ax.bar(x - w/2, rs, w, color="#b0b0b0", label="Test residues"); ax.bar(x + w/2, gs, w, color="#1f77b4", label="Held-out gain")
ax.text(x[0] + w/2, gs.iloc[0] + 1.5, f"{gs.iloc[0]:.1f}%", ha="center", fontsize=8)
ax.text(x[0] - w/2, rs.iloc[0] + 1.5, f"{rs.iloc[0]:.1f}%", ha="center", fontsize=8, color="0.35")
ax.set_xticks(x); ax.set_xticklabels(["Sparsest", "2", "3", "Densest"], fontsize=9)
ax.set_xlabel("Training-density quartile of 10° bins", fontsize=9.5); ax.set_ylabel("Share of total (%)", fontsize=9.5)
ax.tick_params(labelsize=9); ax.set_ylim(0, 92); ax.legend(frameon=False, fontsize=9, loc="upper left")
fig.tight_layout(pad=0.3); buf = io.BytesIO(); fig.savefig(buf, dpi=240, facecolor="white"); buf.seek(0)
P["I"] = Image.open(buf).convert("RGB")
rows = [[("A", "Cohort and partition", "B"), ("B", "Observed mean τ", "C"), ("C", "Additive fit", "D1")],
        [("D", "Joint − additive", "D3"), ("E", "Paired prediction gains", "E"), ("F", "Tested model flexibility", "F")],
        [("G", "Regional gain", "G"), ("H", "Residue-group gain", "H"), ("I", "Gain at sparse margins", "I")]]
W, gap, title_h, pad = src.width, 30, 70, 20
font = ImageFont.truetype(str(pathlib.Path(matplotlib.get_data_path()) / "fonts/ttf/DejaVuSans-Bold.ttf"), 40)
built = []
for row in rows:
    ims = [P[key] for _, _, key in row]
    h = max(im.height for im in ims)
    ims = [im.resize((round(im.width * h / im.height), h)) for im in ims]
    s = (W - 2 * pad - gap * (len(ims) - 1)) / sum(im.width for im in ims)
    ims = [im.resize((round(im.width * s), round(im.height * s)), Image.LANCZOS) for im in ims]
    canvas = Image.new("RGB", (W, title_h + ims[0].height + 25), "white"); dr = ImageDraw.Draw(canvas); xx = pad
    for (L, title, _), im in zip(row, ims):
        canvas.paste(im, (xx, title_h)); dr.text((xx + 10, 12), f"{L}  {title}", fill="black", font=font); xx += im.width + gap
    built.append((canvas, s))
H = sum(c.height for c, _ in built) + pad
out = Image.new("RGB", (W, H), "white"); yy = pad // 2
for c, s in built: out.paste(c, (0, yy)); yy += c.height
fn = T / "paper/figures/Figure2_atlas_prediction.png"; out.save(fn, dpi=(240, 240))
print(fn.name, out.size, "row scales", [round(s, 3) for _, s in built], "print height at 7.2 in:", round(H / W * 7.2, 2), "in")
