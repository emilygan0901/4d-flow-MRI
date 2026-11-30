"""Literature mind map, with reference numbers matching the planning report (v17) reference list."""
from pathlib import Path

W, H = 2600, 1520
FAM = {
    "lds":  dict(bg="#FDF2EC", bd="#E0703F", hd="#FCE3D7", tx="#8A3A16", ef="#F7C7B2", es="#D35E2B"),
    "flow": dict(bg="#EEF4FC", bd="#3B7DD8", hd="#E1ECFA", tx="#1D4E8F", ef="#BCD5F3", es="#2F6FC6"),
    "hb":   dict(bg="#EAF7F4", bd="#2A9D8A", hd="#D8F1EC", tx="#145F54", ef="#A6DFD4", es="#23907E"),
    "dl":   dict(bg="#F3F0FC", bd="#6B57C9", hd="#E7E2F8", tx="#3D2E8A", ef="#D3CAF3", es="#5C49BD"),
}
INK, MUTED, EDGE = "#1F2328", "#4B5563", "#7A828E"
out = []

def esc(s): return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")

def text(x, y, s, size=17, weight=400, fill=INK, anchor="middle", halo=False):
    lines = s.split("\n"); lh = size * 1.22
    y0 = y - (len(lines) - 1) * lh / 2
    h = ' paint-order="stroke" stroke="#FFFFFF" stroke-width="7" stroke-linejoin="round"' if halo else ""
    for i, ln in enumerate(lines):
        out.append(f'<text x="{x}" y="{y0 + i * lh}" font-size="{size}" font-weight="{weight}" fill="{fill}" '
                   f'text-anchor="{anchor}" dominant-baseline="central"{h}>{esc(ln)}</text>')

def rect(x, y, w, h, fill, stroke, sw=1.6, r=8, dash=None):
    d = f' stroke-dasharray="{dash}"' if dash else ""
    out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="{r}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{d}/>')

def ellipse(cx, cy, rx, ry, label, fam=None, size=22):
    f = FAM[fam] if fam else dict(ef="#ECEEF1", es="#4B5563", tx=INK)
    out.append(f'<ellipse cx="{cx}" cy="{cy}" rx="{rx}" ry="{ry}" fill="{f["ef"]}" stroke="{f["es"]}" stroke-width="2.4"/>')
    text(cx, cy, label, size, 700, f["tx"])

def cluster(x, y, w, fam, title, items, item_h=54, gap=10):
    """Concept header with its examples listed underneath. Returns the cluster bounding box."""
    f = FAM[fam]
    hh = 46
    h = 14 + hh + 14 + len(items) * (item_h + gap) + 4
    rect(x - 12, y - 12, w + 24, h + 10, f["bg"], "none", 0, 14)
    rect(x, y, w, hh, f["hd"], f["bd"], 1.8, 9)
    text(x + w / 2, y + hh / 2, title, 20, 600, f["tx"])
    ix, iw = x + 34, w - 34
    top = y + hh + 14
    ys = []
    for i, it in enumerate(items):
        iy = top + i * (item_h + gap)
        rect(ix, iy, iw, item_h, "#FFFFFF", f["bd"], 1.4, 6)
        text(ix + iw / 2, iy + item_h / 2, it, 16.5)
        ys.append(iy + item_h / 2)
    lx = x + 16
    out.append(f'<line x1="{lx}" y1="{y + hh}" x2="{lx}" y2="{ys[-1]}" stroke="{EDGE}" stroke-width="1.6"/>')
    for yy in ys:
        out.append(f'<line x1="{lx}" y1="{yy}" x2="{ix - 2}" y2="{yy}" stroke="{EDGE}" stroke-width="1.6" marker-end="url(#a)"/>')
    return (x, y, w, h)

def edge(x1, y1, x2, y2, label=None, lx=None, ly=None, dash=False, pts=None):
    d = ' stroke-dasharray="8 6"' if dash else ""
    if pts:
        p = " ".join(f"{a},{b}" for a, b in [(x1, y1)] + pts + [(x2, y2)])
        out.append(f'<polyline points="{p}" fill="none" stroke="{EDGE}" stroke-width="1.8"{d} marker-end="url(#a)"/>')
    else:
        out.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{EDGE}" stroke-width="1.8"{d} marker-end="url(#a)"/>')
    if label:
        text(lx if lx is not None else (x1 + x2) / 2, ly if ly is not None else (y1 + y2) / 2, label, 16, 500, MUTED, halo=True)

# ---------------- clusters ----------------
gen = cluster(70, 150, 320, "lds", "Genetics", ["TGF-β pathway genes [3][5]\nTGFBR1/2, SMAD2/3, TGFB2/3", "~75% de novo,\n~25% inherited [5]", "~1 in 100,000 people [4]"])
prob = cluster(420, 150, 310, "lds", "Problems caused", ["Aortic dilatation and\ndissection [1][3][4]", "Dissection below surgical\nthresholds [1][6]", "Aneurysms and tortuosity\nin other arteries [1][5]", "Heterogeneous expression\nbetween and within families [4][5]"])
clin = cluster(770, 230, 290, "lds", "Clinical features", ["Arterial tortuosity [1][5]", "Craniofacial, skeletal and\nskin features [4][5]"])
mfs = cluster(1095, 150, 300, "lds", "Marfan syndrome [7][9][12]", ["Caused by FBN1\n(fibrillin-1) [5]", "Overlapping phenotype · LDS\ndissects at smaller size [1][5]", "Similar IRF, WSS and\nstiffness changes [7][8]", "Higher SFRR in proximal\ndescending aorta in LDS [8]"])
treat = cluster(420, 560, 310, "lds", "Treatment", ["Beta-blockers or ARBs [5]", "Gene-specific surgical\nthresholds [5]"])
diag = cluster(770, 650, 290, "lds", "Diagnosis", ["Echocardiography [5]", "CT or MR angiography,\nhead to pelvis [5]", "Genetic testing [3][5]", "Serial aortic diameter [5]"])

meas = cluster(1430, 270, 265, "flow", "Measurement", ["3D velocity across the\ncardiac cycle [2]", "Standardised consensus\nprotocol [2]"])
seg = cluster(1725, 150, 265, "flow", "Segmentation target", ["Thoracic lumen on\nderived angiogram [8][22]", "Include descending\naorta [7][8]", "TotalSegmentator MRI [24],\nnnU-Net [25]"])
wf = cluster(2030, 110, 250, "flow", "Imaging workflow", ["Patient preparation ·\nECG, breathing [2]", "Acquisition · VENC,\nECG and resp. gating [2]", "Pre-processing · phase,\nnoise, aliasing [2][21]", "Segmentation on derived\nangiogram [13][23]", "Post-processing ·\npathlines, vortices [2]", "Flow and parameter\nquantification [7][8]"], item_h=52, gap=9)
pre = cluster(2318, 330, 252, "flow", "Pre-processing options", ["Background phase ·\nWAR+MSAC, WRLS [22]", "Anti-aliasing · Laplacian\nunwrapping [21]", "Centreline · VMTK [26]", "Pipelines · SlicerHeart\n[22], automated [20]"])

par = cluster(2030, 790, 260, "hb", "Predefined parameters", ["WSS · wall loading [7][9][10]", "PWV · stiffness [2][8]", "IRF · rotation [7][8]", "SFRR · flow reversal [8]"], item_h=46)
stats = cluster(2318, 790, 252, "hb", "Statistical analysis", ["Group comparison [7][8]", "Phenotyping by\nclustering [12]"], item_h=50)
lim = cluster(2318, 1005, 252, "hb", "Limitations", ["Sparse sampling at\nselected planes [8][12]", "Values depend on\nprocessing software [11]", "Small cohorts, parameters\nfixed in advance [8][12]"], item_h=52)

apps = cluster(70, 520, 290, "dl", "Current applications", ["Aortic segmentation\n[13][23]", "Automated analysis\npipelines [20]", "Classification on handcrafted\nfeatures [14]", "Unsupervised clustering of\nhaemodynamics [15]"])
small = cluster(70, 930, 290, "dl", "Small-data strategies", ["Small studies overestimate\nperformance [16]", "Subject-level nested\ncross-validation [16][37]", "Limited benefit of transfer\nlearning [17]", "Compact models with a\nlinear baseline [16][17]"])
interp = cluster(440, 860, 280, "dl", "Interpretability", ["Sanity checks by weight\nrandomisation [18]", "Saliency unreliable in\nmedical images [19]"])
arch = cluster(985, 1135, 258, "dl", "Approach in this project", ["Convolutional autoencoder\n(unsupervised)", "PCA linear baseline", "nnU-Net as fallback [25]"], item_h=48)

# findings row
f = FAM["hb"]
rect(1600, 1240, 975, 182, f["bg"], "none", 0, 14)
rect(1700, 1252, 240, 46, f["hd"], f["bd"], 1.8, 9); text(1820, 1275, "Findings", 20, 600, f["tx"])
fx = [1612, 1805, 1998, 2191, 2384]
ftxt = ["Changes precede\ndilation [7]", "Altered in LDS,\nlike Marfan [8]", "Inconsistent WSS\ndirection [7][9][10]", "Flow and diameter\ncan disagree [12]", "No outcome\nprediction yet [2][8]"]
out.append(f'<line x1="{fx[0] + 90}" y1="1322" x2="{fx[-1] + 90}" y2="1322" stroke="{EDGE}" stroke-width="1.6"/>')
out.append(f'<line x1="1820" y1="1298" x2="1820" y2="1322" stroke="{EDGE}" stroke-width="1.6"/>')
for x0, s in zip(fx, ftxt):
    out.append(f'<line x1="{x0 + 90}" y1="1322" x2="{x0 + 90}" y2="1344" stroke="{EDGE}" stroke-width="1.6" marker-end="url(#a)"/>')
    rect(x0, 1346, 180, 62, "#FFFFFF", f["bd"], 1.4, 6); text(x0 + 90, 1377, s, 16.5)

# project data boxes
rect(1290, 612, 225, 92, "#FFFFFF", MUTED, 1.8, 8); rect(1290, 612, 225, 34, "#ECEEF1", MUTED, 1.8, 8)
text(1402, 629, "Cohort", 19, 600); text(1402, 675, "21 LDS patients\n12 healthy volunteers", 16.5)
rect(1735, 640, 270, 202, "#FFFFFF", MUTED, 1.8, 8); rect(1735, 640, 270, 34, "#ECEEF1", MUTED, 1.8, 8)
text(1870, 657, "Protocol", 19, 600)
for i, s in enumerate(["Magnitude + 3 velocity images", "40 cardiac frames, 45 ms each", "2.4 mm isotropic voxels", "Scan time 15–20 min", "Resp. gating, 50% acceptance", "Partial Fourier 6/8, 6/8"]):
    text(1750, 694 + i * 24, "• " + s, 16, anchor="start")

# gap and objectives
rect(1250, 968, 310, 74, "#F1FAF5", "#2E9A5C", 2.2, 10, dash="9 6")
text(1405, 1005, "Gap · no deep learning on 4D Flow\nMRI velocity fields in LDS", 17.5, 600, "#1E6B40")
objs = ["O1 · H1  Established parameters\nas a validated reference", "O2 · H2  Unsupervised features\nbeyond established parameters", "O3 · H3  Physiological plausibility\nof learned features"]
for i, s in enumerate(objs):
    oy = 1110 + i * 72
    rect(1285, oy, 275, 60, "#FFFFFF", INK, 1.8, 8); text(1422, oy + 30, s, 16.5, 500)
    out.append(f'<line x1="1268" y1="{oy + 30}" x2="1283" y2="{oy + 30}" stroke="{EDGE}" stroke-width="1.8" marker-end="url(#a)"/>')
out.append(f'<line x1="1268" y1="1042" x2="1268" y2="{1110 + 2 * 72 + 30}" stroke="{EDGE}" stroke-width="1.8"/>')
text(1330, 1072, "shapes", 16, 500, MUTED, halo=True)

# ---------------- main areas ----------------
ellipse(905, 545, 150, 64, "LOEYS-DIETZ\nSYNDROME", "lds")
ellipse(1855, 545, 145, 62, "4D FLOW MRI", "flow")
ellipse(1830, 1135, 150, 64, "HAEMODYNAMIC\nBIOMARKERS", "hb")
ellipse(745, 1170, 145, 62, "DEEP\nLEARNING", "dl")
ellipse(1402, 840, 230, 92, "Deep Learning Analysis of\nCardiac 4D Flow MRI in Patients\nwith Loeys-Dietz Syndrome", None, 21)

# ---------------- edges ----------------
edge(390, 200, 418, 200)                                            # genetics -> problems
edge(800, 492, 733, 330, "causes", 772, 430)
edge(905, 481, 905, 440, "presents with", 962, 462)
edge(1000, 496, 1120, 430, "is compared with", 1092, 485)
edge(905, 609, 905, 648, "is diagnosed by", 975, 627)
edge(770, 710, 733, 650, "guides", 742, 690)
edge(1055, 545, 1708, 545, "is imaged with", 1380, 528)
edge(1790, 488, 1700, 440, "provides", 1745, 482)
edge(1860, 483, 1860, 418, "defines", 1905, 455)
edge(2000, 540, 2028, 133, pts=[(2012, 540), (2012, 133)], label="follows", lx=2012, ly=470)
out[-2] = out[-2]  # keep
edge(1880, 607, 1880, 638, "acquired with", 1950, 622)
edge(2282, 318, 2316, 353)                                          # workflow pre-processing -> options
edge(2160, 650, 2160, 788, "produces", 2225, 725)
edge(1900, 1075, 2028, 830, "include", 1985, 950)
edge(2290, 812, 2316, 812)                                          # parameters -> statistics
edge(1980, 1135, 2316, 1080, "limit", 2140, 1092)
edge(1830, 1199, 1820, 1250, "have shown", 1880, 1222)
edge(1690, 1110, 1562, 1030, "leave open", 1640, 1052)
# centre
edge(1240, 775, 1040, 592, "characterises", 1140, 660)
edge(1402, 748, 1402, 706, "studies", 1450, 727)
edge(1570, 778, 1745, 592, "is measured by", 1680, 690)
edge(1402, 932, 1402, 966, "addresses", 1470, 950)
edge(1580, 900, 1735, 1080, "is benchmarked against", 1700, 975)
edge(1230, 905, 860, 1125, "is enabled by", 1060, 1005)
# deep learning
edge(890, 1150, 1248, 1020, "not yet applied to", 1100, 1068)
edge(890, 1195, 983, 1215, "is built on", 935, 1245)
edge(690, 1112, 610, 1022, "is explained by", 690, 1060)
edge(600, 1170, 362, 1060, "needs", 470, 1110, pts=[(380, 1170)])
edge(640, 1210, 362, 640, "is applied to", 395, 900, pts=[(395, 1210), (395, 640)])
# cross-links between areas
edge(230, 424, 66, 1050, "rarity requires", 140, 440, dash=True, pts=[(230, 440), (42, 440), (42, 1050)])
edge(575, 488, 215, 506, "motivates", 400, 496, dash=True, pts=[(575, 496), (215, 496)])

# ---------------- legend ----------------
ly = 1478
lg = []
out.append(f'<ellipse cx="90" cy="{ly}" rx="26" ry="14" fill="#ECEEF1" stroke="#4B5563" stroke-width="2"/>'); text(128, ly, "Main research area", 18, anchor="start")
rect(330, ly - 14, 52, 28, "#ECEEF1", MUTED, 1.6, 6); text(394, ly, "Important concept", 18, anchor="start")
rect(590, ly - 14, 52, 28, "#FFFFFF", MUTED, 1.4, 5); text(654, ly, "Example, with report references", 18, anchor="start")
rect(950, ly - 14, 52, 28, "#FFFFFF", MUTED, 1.6, 5); rect(950, ly - 14, 52, 10, "#ECEEF1", MUTED, 1.6, 5); text(1014, ly, "Project data", 18, anchor="start")
rect(1160, ly - 14, 52, 28, "#F1FAF5", "#2E9A5C", 2, 6, dash="7 5"); text(1224, ly, "Gap in the literature", 18, anchor="start")
rect(1430, ly - 14, 52, 28, "#FFFFFF", INK, 1.8, 6); text(1494, ly, "Objective and hypothesis", 18, anchor="start")
out.append(f'<line x1="1730" y1="{ly}" x2="1782" y2="{ly}" stroke="{EDGE}" stroke-width="1.8" stroke-dasharray="8 6"/>'); text(1796, ly, "Cross-link between research areas", 18, anchor="start")
text(2575, ly, "Numbers refer to the planning report reference list", 15, anchor="end", fill=MUTED)

svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}" font-family="Inter, Arial, sans-serif">'
       f'<defs><marker id="a" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
       f'<path d="M0,0 L10,5 L0,10 z" fill="{EDGE}"/></marker></defs><rect width="{W}" height="{H}" fill="#FFFFFF"/>'
       + "".join(out) + "</svg>")
here = Path(__file__).resolve().parent
(here / "Figure_literature_map.svg").write_text(svg, encoding="utf8")
print("svg written")
