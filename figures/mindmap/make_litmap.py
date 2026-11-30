"""Literature concept map (publication version). Reference numbers follow the planning report list.

Layout is computed on a fixed column grid, text is wrapped with Roboto metrics, and every edge is
checked against every box so that nothing overlaps. Fonts are embedded so the SVG renders identically
everywhere.
"""
import base64, math, sys
from pathlib import Path
from PIL import ImageFont

HERE = Path(__file__).resolve().parent
FD = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE / "fonts"
MEAS = {w: ImageFont.truetype(str(FD / f"Roboto-{w}.ttf"), 100) for w in (400, 500, 700)}
def tw(s, size, w=400): return MEAS[w].getlength(s) * size / 100

W, H = 2000, 1236
CW, G, X0 = 222, 26, 24
col = lambda i: X0 + i * (CW + G)
ES, CS, MS, LS = 14.5, 16.5, 19, 13.5          # example, concept, main and edge-label sizes
LH = 18                                         # example line height
FAM = {"lds": ("#FDECE4", "#C2532B", "#5E220D", "#F6C9B6"), "img": ("#E6F0FB", "#2D6DB5", "#0F3359", "#BCD6F3"),
       "bio": ("#E0F4F2", "#1D8A80", "#0A3E39", "#B2E3DD"), "dl": ("#EEEBFB", "#5B4BB7", "#271E62", "#D3CBF5")}
INK, MUTED, EDGE = "#1C232A", "#56616D", "#7D8893"
svg, boxes, labels = [], [], []

def esc(s): return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
def wrap(s, width, size):
    words = []
    for w in s.split(" "):
        if w.startswith("[") and words: words[-1] += " " + w
        else: words.append(w)
    lines, cur = [], ""
    for w in words:
        t = (cur + " " + w).strip()
        if tw(t, size) <= width or not cur: cur = t
        else: lines.append(cur); cur = w
    return lines + [cur]
def text(x, y, lines, size, weight=400, fill=INK, anchor="middle", lh=None):
    lh = lh or size * 1.24
    y0 = y - (len(lines) - 1) * lh / 2
    for i, ln in enumerate(lines):
        svg.append(f'<text x="{x:.1f}" y="{y0 + i * lh:.1f}" font-size="{size}" font-weight="{weight}" fill="{fill}" text-anchor="{anchor}" dominant-baseline="central">{esc(ln)}</text>')
def rect(x, y, w, h, fill, stroke, sw=1.3, r=6, dash=None, name=None, solid=True):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    svg.append(f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')
    if name and solid: boxes.append((name, x, y, x + w, y + h))

import json, os, re as _re
_RM = json.load(open(os.environ["REFMAP"])) if os.environ.get("REFMAP") else None
def renum(s):
    if not _RM: return s
    def grp(m):
        nums = sorted(_RM[n] for n in _re.findall(r"\[(\d+)\]", m.group(0)))
        return "".join(f"[{n}]" for n in nums)
    return _re.sub(r"(?:\[\d+\])+", grp, s)

class Cluster:
    def __init__(s, name, fam, title, items, ci, y, width=CW):
        s.name, s.fam, s.title, s.items, s.x, s.y, s.w = name, fam, renum(title), [renum(t) for t in items], col(ci), y, width
        s.iw = s.w - 30
        s.wr = [wrap(t, s.iw - 12, ES) for t in s.items]
        s.hh = 38
        s.ih = [len(l) * LH + 14 for l in s.wr]
        s.h = s.hh + 10 + sum(s.ih) + 7 * (len(items) - 1)
    def draw(s):
        bg, bd, tx, _ = FAM[s.fam]
        rect(s.x - 10, s.y - 10, s.w + 20, s.h + 20, bg + "8C", "none", 0, 12)
        rect(s.x, s.y, s.w, s.hh, bg, bd, 1.4, 8, name=s.name)
        text(s.x + s.w / 2, s.y + s.hh / 2, [s.title], CS, 500, tx)
        lx, ix, yy, mids = s.x + 12, s.x + 30, s.y + s.hh + 10, []
        for lines, h in zip(s.wr, s.ih):
            rect(ix, yy, s.iw, h, "#FFFFFF", bd, 1.1, 3, name=s.name)
            text(ix + s.iw / 2, yy + h / 2, lines, ES, lh=LH)
            mids.append(yy + h / 2); yy += h + 7
        svg.append(f'<path d="M{lx} {s.y + s.hh} V{mids[-1]}" class="e"/>')
        for m in mids: svg.append(f'<path d="M{lx} {m} H{ix - 1}" class="e" marker-end="url(#ah)"/>')
        boxes.append((s.name + "_panel", s.x - 10, s.y - 10, s.x + s.w + 10, s.y + s.h + 10))
    # anchors
    def top(s, f=0.5): return (s.x + s.w * f, s.y)
    def bottom(s, f=0.5): return (s.x + s.w * f, s.y + s.h)
    def hleft(s): return (s.x, s.y + s.hh / 2)
    def hright(s): return (s.x + s.w, s.y + s.hh / 2)

class Ell:
    def __init__(s, name, fam, lines, cx, cy, rx=118, ry=50, size=MS):
        s.name, s.fam, s.lines, s.cx, s.cy, s.rx, s.ry, s.size = name, fam, lines, cx, cy, rx, ry, size
    def draw(s):
        fill, stroke, tx = (FAM[s.fam][3], FAM[s.fam][1], FAM[s.fam][2]) if s.fam else ("#E9ECEF", "#4A535D", INK)
        sw = 2.2 if not s.fam else 1.6
        svg.append(f'<ellipse cx="{s.cx}" cy="{s.cy}" rx="{s.rx}" ry="{s.ry}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"/>')
        text(s.cx, s.cy, s.lines, s.size, 700, tx)
        boxes.append((s.name, s.cx - s.rx * 0.92, s.cy - s.ry * 0.85, s.cx + s.rx * 0.92, s.cy + s.ry * 0.85))
    def at(s, deg):
        a = math.radians(deg); return (s.cx + s.rx * math.cos(a), s.cy - s.ry * math.sin(a))

edges = []
def edge(p, q, label=None, lpos=0.5, src=None, dst=None, dash=False, via=None, loff=(0, 0), at=None):
    pts = [p] + (via or []) + [q]
    edges.append((pts, src, dst))
    d = "M" + " L".join(f"{a:.1f} {b:.1f}" for a, b in pts)
    svg.append(f'<path d="{d}" class="e{" lk" if dash else ""}" marker-end="url(#ah)"/>')
    if label:
        # label on the longest segment
        segs = list(zip(pts[:-1], pts[1:])); (a, b) = max(segs, key=lambda s: math.dist(*s))
        lx, ly = a[0] + (b[0] - a[0]) * lpos + loff[0], a[1] + (b[1] - a[1]) * lpos + loff[1]
        labels.append((label, at[0], at[1]) if at else (label, lx, ly))

# ---------------- clusters ----------------
C = {}
def cl(*a, **k): c = Cluster(*a, **k); C[c.name] = c; return c
Y = 420                                         # row of the LDS and 4D Flow MRI ellipses
cl("gen", "lds", "Genetics", ["TGF-β pathway genes TGFBR1/2, SMAD2/3, TGFB2/3 [3][5]", "Autosomal dominant inheritance [3][5]", "Estimated 1 in 50,000 people [41]"], 0, 24)
cl("prob", "lds", "Problems caused", ["Aortic dilatation and dissection [1][3][4]", "Dissection below surgical thresholds [1][6]", "Aneurysms and tortuosity in other arteries [1][5]", "Heterogeneous expression [4][5]"], 1, 24)
cl("clin", "lds", "Clinical features", ["Arterial tortuosity [1][5]", "Craniofacial, skeletal and skin features [4][5]"], 2, 130)
cl("mfs", "lds", "Marfan syndrome [7][9][12]", ["Caused by FBN1 (fibrillin-1) [5]", "Overlapping phenotype, LDS dissects at smaller size [1][5]", "Similar IRF, WSS and stiffness changes [7][8]", "Higher SFRR in proximal descending aorta in LDS [8]"], 3, 24)
cl("meas", "img", "Measurement", ["3D velocity across the cardiac cycle [2]", "Standardised consensus protocol [2]"], 4, 130)
cl("seg", "img", "Segmentation target", ["Thoracic lumen on derived angiogram [8][22]", "Include descending aorta [7][8]", "TotalSegmentator MRI [24], nnU-Net [25]"], 5, 24)
cl("wf", "img", "Imaging workflow", ["Patient preparation · ECG, breathing [2]", "Acquisition · VENC, ECG and respiratory gating [2]", "Pre-processing · phase, noise, aliasing [2][21]", "Segmentation on derived angiogram [13][23]", "Post-processing · pathlines, vortices [2]", "Flow and parameter quantification [7][8]"], 6, 24)
cl("opt", "img", "Pre-processing options", ["Background phase · WAR+MSAC, WRLS [22]", "Anti-aliasing · Laplacian unwrapping [21]", "Centreline · VMTK [26]", "Pipelines · SlicerHeart [22], automated aortic [20]"], 7, 150)
cl("treat", "lds", "Treatment", ["Beta-blockers or ARBs [5]", "Gene-specific surgical thresholds [5]"], 1, 588)
cl("diag", "lds", "Diagnosis", ["Echocardiography and CT/MR angiography [5]", "Genetic testing [3][5]", "Serial aortic diameter [5]"], 2, 528)
cl("apps", "dl", "Current applications", ["Aortic segmentation [13][23]", "Automated analysis pipelines [20]", "Classification on handcrafted features [14]", "Unsupervised clustering of haemodynamics [15]"], 0, 400)
cl("par", "bio", "Predefined parameters", ["WSS · wall loading [7][9][10]", "PWV · stiffness [2][8]", "IRF · rotation [7][8]", "SFRR · flow reversal [8]"], 6, 588)
cl("stat", "bio", "Statistical analysis", ["Group comparison [7][8]", "Phenotyping by clustering [12]"], 7, 588)

# ---------------- main areas ----------------
lds = Ell("lds", "lds", ["LOEYS-DIETZ", "SYNDROME"], col(2) + CW / 2, Y)
img = Ell("img", "img", ["4D FLOW MRI"], col(5) + CW / 2, Y)
ctr = Ell("ctr", None, ["Deep Learning / Machine Learning", "Analysis of Cardiac 4D Flow MRI", "in Patients with", "Loeys-Dietz Syndrome"], (col(3) + col(4) + CW) / 2, Y + 240, 200, 82, 17.5)
dl = Ell("dl", "dl", ["DEEP", "LEARNING"], col(1) + CW / 2 + 30, Y + 420)
bio = Ell("bio", "bio", ["HAEMODYNAMIC", "BIOMARKERS"], col(5) + CW / 2, Y + 510)
cl("small", "dl", "Small-data strategies", ["Small studies overestimate performance [16]", "Subject-level nested cross-validation [16][37]", "Limited benefit of transfer learning [17]", "Compact models with a linear baseline [16][17]"], 0, dl.cy - 19)
cl("interp", "dl", "Interpretability", ["Sanity checks by weight randomisation [18]", "Saliency unreliable in medical images [19]"], 2, dl.cy + 62)
cl("arch", "dl", "Architectures", ["CNNs for aortic segmentation [13][23][25]", "Convolutional autoencoder (this project)", "PCA as a linear baseline (this project)"], 1, dl.cy + 100)
cl("lim", "bio", "Limitations", ["Sparse sampling at selected planes [8][12]", "Values depend on processing software [11]", "Small cohorts, parameters fixed in advance [8][12]"], 7, C["stat"].y + C["stat"].h + 46)

# project data boxes
def proj(name, x, y, w, title, lines, bullets=False):
    h = 34 + 12 + len(lines) * 20
    rect(x, y, w, h, "#FFFFFF", "#4A535D", 1.3, 8, name=name)
    svg.append(f'<path d="M{x + 1} {y + 33} V{y + 8} Q{x + 1} {y + 1} {x + 8} {y + 1} H{x + w - 8} Q{x + w - 1} {y + 1} {x + w - 1} {y + 8} V{y + 33} Z" fill="#E9ECEF"/>')
    svg.append(f'<path d="M{x} {y + 34} H{x + w}" stroke="#4A535D" stroke-width="1"/>')
    text(x + w / 2, y + 17, [title], 15.5, 700)
    for i, l in enumerate(lines):
        if bullets: text(x + 16, y + 46 + i * 20 + 4, ["•  " + l], ES, anchor="start")
        else: text(x + w / 2, y + 46 + i * 20 + 4, [l], ES)
    return (x, y, w, h)
cohort = proj("cohort", ctr.cx - 100, Y + 40, 200, "Cohort", ["21 LDS patients", "12 healthy volunteers"])
protocol = proj("protocol", col(5) - 6, Y + 82, CW + 12, "Protocol", ["Magnitude + 3 velocity images", "40 cardiac frames, 45 ms each", "2.4 mm isotropic voxels", "Scan time 15–20 min", "Resp. gating, 50% acceptance", "Partial Fourier 6/8, 6/8"], True)

# gap
gx, gy, gw, gh = ctr.cx - 150, ctr.cy + ctr.ry + 40, 300, 58
rect(gx, gy, gw, gh, "#E5F5EC", "#24834F", 1.8, 8, dash="6 4", name="gap")
text(ctr.cx, gy + gh / 2, ["Gap · deep learning not yet applied to", "4D Flow MRI velocity fields in LDS"], 15, 500, "#0F4428")

# findings row
fh_y = max(C["lim"].y + C["lim"].h, bio.cy + bio.ry) + 62
fw, fstep = 200, 218
fx = [col(7) + CW - fw - (4 - i) * fstep for i in range(5)]
fy = fh_y + 66
f_items = [renum(t) for t in ["Changes precede dilation [7]", "Altered in LDS, like Marfan [8]", "Inconsistent WSS direction [7][9][10]", "Flow and diameter can disagree [12]", "No outcome prediction yet [2][8]"]]
bg, bd, tx, _ = FAM["bio"]
fcx = bio.cx
rect(fx[0] - 14, fh_y - 10, fx[-1] + fw + 14 - (fx[0] - 14), 66 + 52 + 20, bg + "8C", "none", 0, 12)
boxes.append(("find_panel", fx[0] - 14, fh_y - 10, fx[-1] + fw, fh_y + 128))
rect(fcx - 100, fh_y, 200, 38, bg, bd, 1.4, 8, name="find")
text(fcx, fh_y + 19, ["Findings"], CS, 500, tx)
svg.append(f'<path d="M{fcx} {fh_y + 38} V{fh_y + 50}" class="e"/><path d="M{fx[0] + fw / 2} {fh_y + 50} H{fx[-1] + fw / 2}" class="e"/>')
for x0, t in zip(fx, f_items):
    svg.append(f'<path d="M{x0 + fw / 2} {fh_y + 50} V{fy - 1}" class="e" marker-end="url(#ah)"/>')
    rect(x0, fy, fw, 52, "#FFFFFF", bd, 1.1, 3, name="find")
    text(x0 + fw / 2, fy + 26, wrap(t, fw - 12, ES), ES, lh=LH)

for c in C.values(): c.draw()
for e in (lds, img, ctr, dl, bio): e.draw()

# ---------------- edges ----------------
c = C
gut = lambda i: col(i) - G / 2                  # x of the gutter left of column i
edge(c["gen"].hright(), c["prob"].hleft(), src="gen", dst="prob")
edge(lds.at(135), c["prob"].bottom(0.62), "causes", src="lds", dst="prob", at=(lds.cx - 120, c["prob"].y + c["prob"].h + 42))
edge(lds.at(90), c["clin"].bottom(), "presents with", src="lds", dst="clin", loff=(50, 0))
edge(lds.at(40), c["mfs"].bottom(0.3), "is compared with", src="lds", dst="mfs", at=(c["mfs"].x + 125, c["mfs"].y + c["mfs"].h + 36))
edge(lds.at(270), c["diag"].top(), "is diagnosed by", src="lds", dst="diag", loff=(60, 0))
edge(c["diag"].hleft(), c["treat"].top(), "guides", src="diag", dst="treat", via=[(c["treat"].x + CW / 2, c["diag"].y + 19)], lpos=0.5)
edge(lds.at(0), img.at(180), "is imaged with", src="lds", dst="img", loff=(0, -13))
edge(img.at(138), c["meas"].bottom(0.62), "provides", src="img", dst="meas", loff=(-30, 4))
edge(img.at(90), c["seg"].bottom(), "defines", src="img", dst="seg", loff=(36, 0))
edge(img.at(0), c["wf"].hleft(), "follows", src="img", dst="wf", via=[(gut(6), img.cy), (gut(6), c["wf"].y + 19)], at=(gut(6) - 32, img.cy - 70))
wf = c["wf"]; mid3 = wf.y + wf.hh + 10 + sum(wf.ih[:2]) + 14 + wf.ih[2] / 2
edge((wf.x + wf.w, mid3), c["opt"].hleft(), src="wf", dst="opt")
edge(img.at(270), (img.cx, protocol[1]), "acquired with", src="img", dst="protocol", loff=(54, 0))
edge(c["wf"].bottom(), c["par"].top(), "produces", src="wf", dst="par", loff=(38, 0))
edge(c["par"].hright(), c["stat"].hleft(), src="par", dst="stat")
edge(bio.at(40), c["par"].bottom(0.25), "include", src="bio", dst="par", loff=(-30, 4))
edge(bio.at(0), c["lim"].hleft(), "are limited by", src="bio", dst="lim", via=[(gut(7), bio.cy), (gut(7), c["lim"].y + 19)], at=((bio.cx + bio.rx + gut(7)) / 2 + 6, bio.cy - 13))
edge(bio.at(270), (bio.cx, fh_y), "have shown", src="bio", dst="find", loff=(48, 0))
edge(bio.at(180), (gx + gw, gy + gh / 2), "leave open", src="bio", dst="gap", via=[(gx + gw + 46, bio.cy), (gx + gw + 46, gy + gh / 2)], at=(gx + gw + 46 + 44, (bio.cy + gy + gh / 2) / 2))
edge(ctr.at(150), lds.at(330), "characterises", src="ctr", dst="lds", at=(812, 548))
edge(ctr.at(30), img.at(210), "is measured by", src="ctr", dst="img", at=(1188, 548))
edge(ctr.at(90), (ctr.cx, cohort[1] + cohort[3]), "studies", src="ctr", dst="cohort", loff=(34, 0))
edge(ctr.at(270), (ctr.cx, gy), "addresses", src="ctr", dst="gap", loff=(44, 0))
edge(ctr.at(330), bio.at(145), "is benchmarked against", src="ctr", dst="bio", loff=(36, -10))
edge(ctr.at(220), dl.at(45), "is enabled by", src="ctr", dst="dl", loff=(-14, -12))
edge(dl.at(12), (gx, gy + gh / 2), "not yet applied to", src="dl", dst="gap", loff=(20, 14))
edge(dl.at(90), c["apps"].hright(), "is applied to", src="dl", dst="apps", via=[(dl.cx, dl.cy - dl.ry - 22), (gut(1), dl.cy - dl.ry - 22), (gut(1), c["apps"].y + 19)], at=((dl.cx + gut(1)) / 2 + 4, dl.cy - dl.ry - 22))
edge(dl.at(180), c["small"].hright(), "needs", src="dl", dst="small", at=((dl.cx - dl.rx + col(0) + CW) / 2 + 2, dl.cy - 14))
edge(dl.at(-22), c["interp"].top(), "is explained by", src="dl", dst="interp", via=[(c["interp"].x + CW / 2, dl.at(-22)[1])], at=(c["interp"].x + CW / 2 + 62, dl.at(-22)[1] + 22))
edge(dl.at(270), c["arch"].top(), "is built on", src="dl", dst="arch", loff=(44, 0))
# cross-links
edge(c["gen"].bottom(0.5), c["small"].hleft(), "rarity requires", src="gen", dst="small", dash=True,
     via=[(c["gen"].bottom(0.5)[0], c["gen"].y + c["gen"].h + 30), (8, c["gen"].y + c["gen"].h + 30), (8, c["small"].y + 19)], at=(c["gen"].bottom(0.5)[0] - 70, c["gen"].y + c["gen"].h + 30))
my = (c["prob"].y + c["prob"].h + c["apps"].y) / 2 + 6
edge((c["prob"].x + 40, c["prob"].y + c["prob"].h + 10), c["apps"].top(0.5), "motivates", src="prob", dst="apps", dash=True,
     via=[(c["prob"].x + 40, my), (c["apps"].top(0.5)[0], my)], at=(c["apps"].top(0.5)[0] + 70, my))

for t, x, y in labels:
    svg.append(f'<text x="{x:.1f}" y="{y:.1f}" font-size="{LS}" font-weight="500" fill="{MUTED}" text-anchor="middle" dominant-baseline="central" paint-order="stroke" stroke="#FFFFFF" stroke-width="6" stroke-linejoin="round">{esc(t)}</text>')

# ---------------- legend ----------------
ly = H - 34
lg = [("ell", "Main research area"), ("co", "Important concept"), ("ex", "Example, with supporting references"),
      ("proj", "Project data"), ("gap", "Gap in the literature"), ("lk", "Cross-link between research areas")]
x = 24
for kind, lab in lg:
    if kind == "ell": svg.append(f'<ellipse cx="{x + 20}" cy="{ly}" rx="20" ry="11" fill="#E9ECEF" stroke="#4A535D" stroke-width="1.5"/>')
    elif kind == "co": rect(x, ly - 10, 40, 20, "#E9ECEF", "#4A535D", 1.3, 6)
    elif kind == "ex": rect(x, ly - 10, 40, 20, "#FFFFFF", "#4A535D", 1.0, 2)
    elif kind == "proj": rect(x, ly - 10, 40, 20, "#FFFFFF", "#4A535D", 1.3, 4); svg.append(f'<rect x="{x + 1}" y="{ly - 9}" width="38" height="7" rx="3" fill="#E9ECEF"/>')
    elif kind == "gap": rect(x, ly - 10, 40, 20, "#E5F5EC", "#24834F", 1.5, 6, dash="5 3")
    else: svg.append(f'<path d="M{x} {ly} H{x + 40}" class="e lk"/>')
    text(x + 52, ly, [lab], 15, anchor="start")
    x += 52 + tw(lab, 15) + 44
text(W - 24, ly, ["Numbers refer to the planning report reference list"], 13.5, fill=MUTED, anchor="end")

# ---------------- overlap checks ----------------
def seg_hits(a, b, r, pad=3):
    x1, y1, x2, y2 = r[1] - pad, r[2] - pad, r[3] + pad, r[4] + pad
    for i in range(41):
        t = i / 40; x, y = a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t
        if x1 < x < x2 and y1 < y < y2: return True
    return False
problems = []
solid = [b for b in boxes if not b[0].endswith("_panel")]
for pts, s, d in edges:
    for a, b in zip(pts[:-1], pts[1:]):
        for r in solid:
            if r[0] in (s, d): continue
            if seg_hits(a, b, r): problems.append(f"edge {s}->{d} crosses {r[0]}")
for t, x, y in labels:
    w2 = tw(t, LS, 500) / 2 + 3
    for r in solid:
        if r[1] < x + w2 and x - w2 < r[3] and r[2] < y + 9 and y - 9 < r[4]: problems.append(f"label '{t}' overlaps {r[0]}")
panels = [b for b in boxes if b[0].endswith("_panel")]
for i, p in enumerate(panels):
    for q in panels[i + 1:]:
        if p[1] < q[3] and q[1] < p[3] and p[2] < q[4] and q[2] < p[4]: problems.append(f"panel {p[0]} overlaps {q[0]}")
    for e in (lds, img, ctr, dl, bio):
        r = [b for b in boxes if b[0] == e.name][0]
        if p[1] < r[3] and r[1] < p[3] and p[2] < r[4] and r[2] < p[4]: problems.append(f"panel {p[0]} overlaps ellipse {e.name}")
print("\n".join(sorted(set(problems))) or "no overlaps")

# ---------------- write ----------------
def face(w, sub):
    ext = "woff2"; data = base64.b64encode((FD / f"roboto-{sub}-{w}-normal.{ext}").read_bytes()).decode()
    rng = "U+0370-03FF" if sub == "greek" else "U+0000-00FF,U+0131,U+0152-0153,U+02BB-02BC,U+02C6,U+02DA,U+02DC,U+0304,U+0308,U+0329,U+2000-206F,U+2074,U+20AC,U+2122,U+2191,U+2193,U+2212,U+2215,U+FEFF,U+FFFD"
    return f"@font-face{{font-family:'Roboto';font-weight:{w};src:url(data:font/woff2;base64,{data}) format('woff2');unicode-range:{rng}}}"
css = "".join(face(w, s) for w in (400, 500, 700) for s in ("latin", "greek"))
css += f".e{{fill:none;stroke:{EDGE};stroke-width:1.6;stroke-linecap:round;stroke-linejoin:round}}.lk{{stroke-dasharray:6 5}}"
doc = (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {W} {H}" width="{W}" height="{H}" font-family="Roboto, Helvetica, Arial, sans-serif">'
       f'<title>Literature concept map</title><style>{css}</style>'
       f'<defs><marker id="ah" viewBox="0 0 10 10" refX="8.5" refY="5" markerWidth="6.5" markerHeight="6.5" orient="auto-start-reverse"><path d="M0.5 0.8L9.5 5L0.5 9.2z" fill="{EDGE}"/></marker></defs>'
       f'<rect width="100%" height="100%" fill="#FFFFFF"/>' + "".join(svg) + "</svg>")
(HERE / "lds-literature-map.svg").write_text(doc, encoding="utf8")
