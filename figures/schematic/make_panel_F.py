"""Redraw panel F of the study schematic (Figure 2) at a legible size and update the seed count in panel C.

The panel is illustrative (synthetic values), as in the rest of the schematic. Text sizes match the
smallest text used in the other panels (34 px at 3000 px figure width).
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import Rectangle
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image, ImageDraw, ImageFont

FONTDIR = Path("/usr/share/fonts/opentype/inter")
for f in ("Inter-Regular.otf", "Inter-Medium.otf", "Inter-SemiBold.otf", "Inter-Bold.otf"):
    fm.fontManager.addfont(str(FONTDIR / f))
plt.rcParams.update({"font.family": "Inter", "text.color": "#1F2328"})
PX = 72 / 100                       # points per pixel at dpi 100
T, L, S = 40 * PX, 36 * PX, 34 * PX  # title, label and smallest text sizes
INK, MUTED = "#1F2328", "#5A6270"
FLOW = LinearSegmentedColormap.from_list("flow", ["#FFFFFF", "#F6C3D1", "#E94B77", "#8E1238"])
DIAM = LinearSegmentedColormap.from_list("diam", ["#E4E7EA", "#7D8791"])
GENES = {"TGFBR1": "#E8486F", "TGFBR2": "#3C9CA4", "SMAD3": "#7CB342", "TGFB2": "#7B3FA0"}

rng = np.random.default_rng(7)
n = 21
z = np.clip(np.abs(rng.normal(1.2, 0.9, (n, 3))), 0, 4)
z[[2, 6, 11, 15], [1, 2, 1, 0]] = [2.9, 3.3, 3.1, 2.7]
dz = np.clip(rng.normal(0.4, 0.8, n), -1, 3)
dz[[2, 6, 11, 15]] = [0.2, -0.3, 0.4, 0.1]
dz[[0, 1, 8]] = [2.4, 2.8, 2.1]
gene = rng.choice(list(GENES), n, p=[0.45, 0.25, 0.2, 0.1])
surg = rng.random(n) < 0.25

W, H = 1350, 1115
fig = plt.figure(figsize=(W / 100, H / 100), dpi=100)
fig.text(0.5, 0.965, "Each LDS patient vs volunteer baseline", ha="center", va="top", fontsize=T, fontweight="bold")
ax = fig.add_axes([0.085, 0.165, 0.50, 0.72])
cols = [("Asc.", 0, 1), ("Arch", 1, 1), ("Desc.", 2, 1), ("Diameter", 3.25, 0.6), ("Gene", 4.0, 0.45), ("Surgery", 4.6, 0.45)]
for i in range(n):
    y = n - 1 - i
    for j in range(3):
        ax.add_patch(Rectangle((j, y), 1, 1, fc=FLOW(z[i, j] / 4), ec="white", lw=1.5))
    ax.add_patch(Rectangle((3.25, y), 0.6, 1, fc=DIAM((dz[i] + 1) / 4), ec="white", lw=1.5))
    ax.add_patch(Rectangle((4.0, y), 0.45, 1, fc=GENES[gene[i]], ec="white", lw=1.5))
    ax.add_patch(Rectangle((4.6, y), 0.45, 1, fc=INK if surg[i] else "white", ec="#C9CED3", lw=1.2))
    for j in range(3):
        if z[i, j] > 2 and dz[i] < 1:
            ax.add_patch(Rectangle((j + 0.04, y + 0.06), 0.92, 0.88, fc="none", ec=INK, lw=3.2, zorder=5))
ax.set_xlim(-0.02, 5.07); ax.set_ylim(0, n)
ax.set_xticks([c[1] + c[2] / 2 for c in cols])
ax.set_xticklabels([c[0] for c in cols], fontsize=L)
for t in ax.get_xticklabels()[3:]:
    t.set_rotation(90); t.set_va("top")
ax.tick_params(length=0, pad=8, colors=INK)
ax.set_yticks([])
ax.set_ylabel("21 LDS patients", fontsize=L, labelpad=10)
for s in ax.spines.values():
    s.set_visible(False)

lg = fig.add_axes([0.64, 0.12, 0.35, 0.77]); lg.axis("off"); lg.set_xlim(0, 1); lg.set_ylim(0, 1)
y = 0.97
lg.text(0, y, "Flow |z| vs volunteers", fontsize=S, fontweight="semibold", va="top")
grad = np.linspace(0, 1, 256)[None, :]
lg.imshow(grad, extent=(0, 0.8, y - 0.13, y - 0.085), aspect="auto", cmap=FLOW)
lg.add_patch(Rectangle((0, y - 0.13), 0.8, 0.045, fc="none", ec="#C9CED3", lw=1))
for v in (0, 2, 4):
    lg.text(0.8 * v / 4, y - 0.145, str(v), fontsize=S, ha="center", va="top", color=MUTED)
y -= 0.24
lg.text(0, y, "Diameter z", fontsize=S, fontweight="semibold", va="top")
lg.imshow(grad, extent=(0, 0.8, y - 0.13, y - 0.085), aspect="auto", cmap=DIAM)
for v, lab in ((0, "−1"), (1, "3")):
    lg.text(0.8 * v, y - 0.145, lab, fontsize=S, ha="center", va="top", color=MUTED)
y -= 0.24
lg.add_patch(Rectangle((0, y - 0.05), 0.11, 0.045, fc="white", ec=INK, lw=3.2))
lg.text(0.15, y - 0.028, "|z| > 2 with\nnormal diameter", fontsize=S, va="center", linespacing=1.15)
y -= 0.15
lg.text(0, y, "Gene", fontsize=S, fontweight="semibold", va="top")
for k, (g, c) in enumerate(GENES.items()):
    yy = y - 0.075 - 0.058 * k
    lg.add_patch(Rectangle((0, yy - 0.02), 0.11, 0.042, fc=c, ec="none"))
    lg.text(0.15, yy, g, fontsize=S, va="center")
y -= 0.075 + 0.058 * 4
lg.add_patch(Rectangle((0, y - 0.02), 0.11, 0.042, fc=INK, ec="none", clip_on=False))
lg.text(0.15, y, "Prior aortic surgery", fontsize=S, va="center")

here = Path(__file__).resolve().parent
panel = here / "panel_F.png"
fig.savefig(panel, dpi=100, facecolor="white")
plt.close(fig)

src = here.parent / "Figure_study_schematic.png"
im = Image.open(src).convert("RGB")
d = ImageDraw.Draw(im)
d.rectangle((1600, 2530, 2958, 3660), fill="white")
im.paste(Image.open(panel).convert("RGB"), (1605, 2538))
# panel C: three seeds, as in Table 6 and the training code
d.rectangle((925, 2226, 1748, 2284), fill=(246, 231, 167))
f = ImageFont.truetype(str(FONTDIR / "Inter-Regular.otf"), 34)
txt = "kept if stable across 3 seeds (r > 0.8) · then frozen"
w = f.getbbox(txt)[2]
d.text(((931 + 1738) / 2 - w / 2, 2230), txt, font=f, fill=(90, 98, 112))
im.save(src)
print(src)
