from __future__ import annotations

import html
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde
from sklearn.decomposition import PCA
from sklearn.ensemble import RandomForestClassifier
from sklearn.feature_selection import RFECV
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_curve
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import StandardScaler
from sklearn.svm import LinearSVC


ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures" / "svg"
FIGURES.mkdir(parents=True, exist_ok=True)

BLUE = "#0077BB"
CYAN = "#33BBEE"
TEAL = "#009988"
ORANGE = "#EE7733"
RED = "#CC3311"
MAGENTA = "#EE3377"
GREY = "#BBBBBB"
BLACK = "#000000"
WHITE = "#FFFFFF"
VIRIDIS = ["#440154", "#46327E", "#365C8D", "#277F8E", "#1FA187", "#4AC16D", "#9FDA3A", "#FDE725"]
CATEGORICAL = [BLUE, CYAN, TEAL, ORANGE, RED, MAGENTA, GREY, BLACK]


def esc(value: object) -> str:
    return html.escape(str(value), quote=True)


def scale(value: float, source_min: float, source_max: float, dest_min: float, dest_max: float) -> float:
    if source_max == source_min:
        return (dest_min + dest_max) / 2
    return dest_min + (value - source_min) / (source_max - source_min) * (dest_max - dest_min)


class SVG:
    def __init__(self, width: int = 1200, height: int = 900):
        self.width = width
        self.height = height
        self.items: list[str] = []

    def add(self, item: str) -> None:
        self.items.append(item)

    def rect(self, x, y, w, h, fill=WHITE, stroke=BLACK, sw=1.2, rx=0, opacity=1.0):
        self.add(
            f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
            f'rx="{rx}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" opacity="{opacity}"/>'
        )

    def line(self, x1, y1, x2, y2, stroke=BLACK, sw=1.2, dash=None, opacity=1.0):
        dash_attr = f' stroke-dasharray="{dash}"' if dash else ""
        self.add(
            f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
            f'stroke="{stroke}" stroke-width="{sw}" opacity="{opacity}"{dash_attr}/>'
        )

    def circle(self, cx, cy, r, fill, stroke=BLACK, sw=1.0, opacity=1.0):
        self.add(
            f'<circle cx="{cx:.2f}" cy="{cy:.2f}" r="{r:.2f}" fill="{fill}" '
            f'stroke="{stroke}" stroke-width="{sw}" opacity="{opacity}"/>'
        )

    def text(self, x, y, text, size=13, color=BLACK, anchor="start", weight="normal",
             rotate=None, opacity=1.0):
        if color.upper() not in (BLACK, WHITE):
            color = BLACK
        transform = f' transform="rotate({rotate} {x:.2f} {y:.2f})"' if rotate is not None else ""
        self.add(
            f'<text x="{x:.2f}" y="{y:.2f}" font-family="Arial, Helvetica, sans-serif" '
            f'font-size="{size}" fill="{color}" text-anchor="{anchor}" font-weight="{weight}" '
            f'opacity="{opacity}"{transform}>{esc(text)}</text>'
        )

    def polyline(self, points, stroke, sw=1.5, fill="none", opacity=1.0):
        points_text = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        self.add(
            f'<polyline points="{points_text}" fill="{fill}" stroke="{stroke}" '
            f'stroke-width="{sw}" stroke-linejoin="round" stroke-linecap="round" opacity="{opacity}"/>'
        )

    def polygon(self, points, fill, stroke="none", sw=1.0, opacity=1.0):
        points_text = " ".join(f"{x:.2f},{y:.2f}" for x, y in points)
        self.add(
            f'<polygon points="{points_text}" fill="{fill}" stroke="{stroke}" '
            f'stroke-width="{sw}" opacity="{opacity}"/>'
        )

    def path(self, d, fill="none", stroke=BLACK, sw=1.2, opacity=1.0):
        self.add(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}" opacity="{opacity}"/>')

    def arrow(self, x1, y1, x2, y2, color=BLACK, sw=1.5):
        self.line(x1, y1, x2, y2, color, sw)
        angle = math.atan2(y2 - y1, x2 - x1)
        length = 9
        left = (x2 - length * math.cos(angle - 0.45), y2 - length * math.sin(angle - 0.45))
        right = (x2 - length * math.cos(angle + 0.45), y2 - length * math.sin(angle + 0.45))
        self.polygon([(x2, y2), left, right], color)

    def panel(self, x, y, label, title=None):
        self.text(x, y - 10, label, 18, BLACK, weight="bold")
        if title:
            self.text(x + 30, y - 10, title, 13, BLACK)

    def save(self, path: Path):
        body = "\n".join(self.items)
        svg = (
            f'<svg xmlns="http://www.w3.org/2000/svg" width="6.9in" '
            f'height="{self.height / self.width * 6.9:.3f}in" viewBox="0 0 {self.width} {self.height}">'
            f'<rect width="100%" height="100%" fill="white"/>\n{body}\n</svg>'
        )
        path.write_text(svg, encoding="utf-8")


def draw_axis(svg, x, y, w, h, xlabel, ylabel, xticks=None, yticks=None):
    svg.line(x, y, x, y + h, BLACK, 1.3)
    svg.line(x, y + h, x + w, y + h, BLACK, 1.3)
    svg.text(x + w / 2, y + h + 46, xlabel, 13, BLACK, "middle")
    svg.text(x - 52, y + h / 2, ylabel, 13, BLACK, "middle", rotate=-90)
    for value, label in xticks or []:
        px = scale(value, value, value, x, x)
        svg.line(px, y + h, px, y + h + 6, BLACK, 1)
        svg.text(px, y + h + 22, label, 11, BLACK, "middle")
    for value, label in yticks or []:
        py = scale(value, value, value, y + h, y)
        svg.line(x - 6, py, x, py, BLACK, 1)
        svg.text(x - 10, py + 4, label, 11, BLACK, "end")


def draw_boxplot(svg, x, y, w, h, groups, labels, y_min, y_max, colors):
    svg.line(x, y + h, x + w, y + h, BLACK, 1.2)
    svg.line(x, y, x, y + h, BLACK, 1.2)
    n = len(groups)
    step = w / max(n, 1)
    for idx, (values, label, color) in enumerate(zip(groups, labels, colors)):
        center = x + step * (idx + 0.5)
        q1, med, q3 = np.quantile(values, [0.25, 0.5, 0.75])
        low, high = np.min(values), np.max(values)
        bw = min(18, step * 0.55)
        y_low = scale(low, y_min, y_max, y + h, y)
        y_high = scale(high, y_min, y_max, y + h, y)
        y_q1 = scale(q1, y_min, y_max, y + h, y)
        y_q3 = scale(q3, y_min, y_max, y + h, y)
        y_med = scale(med, y_min, y_max, y + h, y)
        svg.line(center, y_low, center, y_high, BLACK, 1)
        svg.rect(center - bw / 2, y_q3, bw, y_q1 - y_q3, color, BLACK, 1, opacity=0.8)
        svg.line(center - bw / 2, y_med, center + bw / 2, y_med, BLACK, 1.7)
        svg.text(center, y + h + 20, label, 10.5, BLACK, "middle", rotate=-45 if len(label) > 5 else 0)


def draw_roc(svg, x, y, w, h, truth, score, color, label):
    fpr, tpr, _ = roc_curve(truth, score)
    points = [(scale(v, 0, 1, x, x + w), scale(t, 0, 1, y + h, y)) for v, t in zip(fpr, tpr)]
    svg.line(x, y + h, x + w, y, GREY, 1, dash="5 5")
    svg.polyline(points, color, 2.2)
    svg.text(x + 12, y + 24 + (0 if color == BLUE else 42), label, 12, color)


def figure_1():
    svg = SVG(1200, 760)
    svg.text(600, 45, "Study design and evidence audit", 24, BLACK, "middle", "bold")
    boxes = [
        (40, 100, 250, 100, "Public data audit", "GEO tissue, donors,\nplatform and matrix checks", BLUE),
        (340, 100, 250, 100, "Bulk NP discovery", "GSE70362: 24 NP\nlow 8 / high 16", TEAL),
        (640, 100, 250, 100, "External validation", "GSE186542: 6 NP\nearly 3 / advanced 3", ORANGE),
        (940, 100, 220, 100, "Excluded from NP", "GSE124272 / GSE150408\nblood", GREY),
        (170, 280, 300, 110, "Gene set", "MitoCarta ∩ CellAge = 48\nExpanded HAGR = 68", CYAN),
        (545, 280, 300, 110, "Differential analysis", "443 DEGs\n1 MSR-DEG: SOD2", RED),
        (890, 280, 240, 110, "Enrichment", "GO / KEGG / Reactome\nweak and direction-mixed", MAGENTA),
        (80, 480, 260, 110, "Machine learning", "LASSO + RF + SVM-RFE\nDonor-grouped nested CV", BLUE),
        (380, 480, 260, 110, "Reproducibility tests", "62 common genes\n51.6% direction agreement", ORANGE),
        (720, 480, 260, 110, "Single-cell localization", "GSE165722\n21,401 QC-passed cells", TEAL),
        (1010, 480, 160, 110, "MR gate", "13/14 models\nformal MR not run", GREY),
    ]
    for x, y, w, h, title, subtitle, color in boxes:
        svg.rect(x, y, w, h, WHITE, color, 2.4, 12)
        svg.rect(x, y, 8, h, color, color, 0, 0)
        svg.text(x + 18, y + 29, title, 15, BLACK, weight="bold")
        for i, line in enumerate(subtitle.split("\n")):
            svg.text(x + 18, y + 53 + i * 20, line, 12, BLACK)

    arrows = [
        (290, 150, 340, 150), (590, 150, 640, 150), (890, 150, 940, 150),
        (465, 200, 335, 280), (465, 200, 300, 480), (640, 335, 640, 480),
        (845, 335, 900, 280), (845, 335, 850, 480), (710, 535, 720, 535),
        (340, 535, 380, 535), (640, 535, 720, 535),
    ]
    for x1, y1, x2, y2 in arrows:
        svg.arrow(x1, y1, x2, y2, "#555555", 1.6)
    svg.text(600, 690, "Final inference: no reproducible multigene diagnostic signature", 17, RED, "middle", "bold")
    svg.save(FIGURES / "Figure_01_study_workflow.svg")


def figure_2():
    metadata = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
    meta = metadata.loc[metadata["dataset"].eq("GSE70362-NP")].copy()
    expression = pd.read_csv(RESULTS / "GSE70362_NP_expression_log2.csv.gz", index_col=0)
    de = pd.read_csv(RESULTS / "GSE70362_NP_all_DEGs.csv")
    svg = SVG(1200, 900)
    svg.text(600, 36, "Bulk expression landscape of GSE70362", 23, BLACK, "middle", "bold")

    # 2A sample distribution
    x0, y0, w0, h0 = 80, 100, 440, 275
    svg.panel(x0, y0, "A", "Sample expression distributions")
    samples = meta["gsm"].tolist()
    values = [expression.loc[:, sample].to_numpy() for sample in samples]
    y_min = min(np.quantile(v, 0.01) for v in values)
    y_max = max(np.quantile(v, 0.99) for v in values)
    colors = [ORANGE if "High" in g else BLUE for g in meta["group"]]
    draw_boxplot(svg, x0 + 35, y0 + 20, w0 - 50, h0 - 45, values, [str(i + 1) for i in range(len(samples))], y_min, y_max, colors)
    for i in range(5):
        value = y_min + (y_max - y_min) * i / 4
        py = scale(value, y_min, y_max, y0 + 20 + h0 - 45, y0 + 20)
        svg.line(x0 + 30, py, x0 + 35, py, BLACK)
        svg.text(x0 + 25, py + 4, f"{value:.1f}", 10, BLACK, "end")
    svg.text(x0 + w0 - 5, y0 + 35, "Blue: low grade", 10, BLUE, "end")
    svg.text(x0 + w0 - 5, y0 + 52, "Orange: high grade", 10, ORANGE, "end")

    # 2B PCA
    x1, y1, w1, h1 = 650, 100, 430, 275
    svg.panel(x1, y1, "B", "PCA of samples")
    x = expression.T.to_numpy()
    z = StandardScaler().fit_transform(x)
    pca = PCA(n_components=2, random_state=0)
    coords = pca.fit_transform(z)
    xmin, xmax = coords[:, 0].min(), coords[:, 0].max()
    ymin, ymax = coords[:, 1].min(), coords[:, 1].max()
    svg.line(x1 + 35, y1 + 20 + h1 - 45, x1 + w1 - 10, y1 + 20 + h1 - 45, BLACK)
    svg.line(x1 + 35, y1 + 20, x1 + 35, y1 + 20 + h1 - 45, BLACK)
    for idx, (px, py) in enumerate(coords):
        cx = scale(px, xmin, xmax, x1 + 45, x1 + w1 - 20)
        cy = scale(py, ymin, ymax, y1 + 20 + h1 - 55, y1 + 30)
        high = meta.iloc[idx]["group"].startswith("High")
        svg.circle(cx, cy, 6.5, ORANGE if high else BLUE, BLACK, 0.7, 0.85)
    svg.text(x1 + w1 / 2, y1 + h1 + 22, f"PC1 ({pca.explained_variance_ratio_[0] * 100:.1f}%)", 12, BLACK, "middle")
    svg.text(x1 + 18, y1 + h1 / 2, f"PC2 ({pca.explained_variance_ratio_[1] * 100:.1f}%)", 12, BLACK, "middle", rotate=-90)

    # 2C volcano
    x2, y2, w2, h2 = 80, 500, 440, 280
    svg.panel(x2, y2, "C", "Differential expression")
    d = de.loc[np.isfinite(de["log2FC"]) & np.isfinite(de["adj.P"])].copy()
    d["mlog"] = -np.log10(np.clip(d["adj.P"], 1e-300, 1))
    nonsig = d.loc[~((d["log2FC"].abs() > 0.5) & (d["adj.P"] < 0.05))]
    if len(nonsig) > 2500:
        nonsig = nonsig.sample(2500, random_state=1)
    sig = d.loc[(d["log2FC"].abs() > 0.5) & (d["adj.P"] < 0.05)]
    xmin, xmax = -2.2, 2.2
    ymax = max(d["mlog"].quantile(0.999), 2)
    px0, py0, pw, ph = x2 + 40, y2 + 15, w2 - 50, h2 - 55
    svg.line(px0, py0 + ph, px0 + pw, py0 + ph, BLACK)
    svg.line(px0, py0, px0, py0 + ph, BLACK)
    for _, row in nonsig.iterrows():
        cx = scale(np.clip(row["log2FC"], xmin, xmax), xmin, xmax, px0, px0 + pw)
        cy = scale(min(row["mlog"], ymax), 0, ymax, py0 + ph, py0)
        svg.circle(cx, cy, 1.6, GREY, GREY, 0.3, 0.45)
    for _, row in sig.iterrows():
        cx = scale(np.clip(row["log2FC"], xmin, xmax), xmin, xmax, px0, px0 + pw)
        cy = scale(min(row["mlog"], ymax), 0, ymax, py0 + ph, py0)
        svg.circle(cx, cy, 2.5, RED if row["log2FC"] > 0 else BLUE, BLACK, 0.3, 0.8)
    svg.text(px0 + pw / 2, py0 + ph + 35, "log2 fold change", 12, BLACK, "middle")
    svg.text(px0 - 45, py0 + ph / 2, "-log10 adjusted P", 12, BLACK, "middle", rotate=-90)
    sod = d.loc[d["gene"].eq("SOD2")].iloc[0]
    sx = scale(np.clip(sod["log2FC"], xmin, xmax), xmin, xmax, px0, px0 + pw)
    sy = scale(min(sod["mlog"], ymax), 0, ymax, py0 + ph, py0)
    svg.circle(sx, sy, 5, MAGENTA, BLACK, 1)
    svg.text(sx + 8, sy - 8, "SOD2", 11, MAGENTA, weight="bold")

    # 2D heatmap
    x3, y3, w3, h3 = 650, 500, 430, 280
    svg.panel(x3, y3, "D", "Top DEGs across NP samples")
    top = de.sort_values("adj.P").head(24)["gene"].tolist()
    heat = expression.loc[top, meta["gsm"]].copy()
    heat = heat.sub(heat.mean(axis=1), axis=0).div(heat.std(axis=1).replace(0, 1), axis=0)
    heat = heat.clip(-2.5, 2.5)
    cell_w = (w3 - 85) / heat.shape[1]
    cell_h = (h3 - 55) / heat.shape[0]
    for r in range(heat.shape[0]):
        for c in range(heat.shape[1]):
            value = heat.iloc[r, c]
            if value >= 0:
                color = f"rgb({int(247 - value / 2.5 * 137)},{int(247 - value / 2.5 * 215)},{int(247 - value / 2.5 * 149)})"
            else:
                color = f"rgb({int(247 + value / 2.5 * 214)},{int(247 + value / 2.5 * 145)},{int(247 + value / 2.5 * 106)})"
            svg.rect(x3 + 70 + c * cell_w, y3 + 15 + r * cell_h, cell_w + 0.2, cell_h + 0.2, color, WHITE, 0.15)
    for r in range(0, heat.shape[0], 3):
        svg.text(x3 + 64, y3 + 15 + r * cell_h + cell_h * 0.75, top[r], 8.5, BLACK, "end")
    for c in range(0, heat.shape[1], 4):
        svg.text(x3 + 70 + c * cell_w + cell_w / 2, y3 + h3 - 22, str(c + 1), 8, BLACK, "middle")
    svg.text(x3 + 70 + (w3 - 85) / 2, y3 + h3 - 4, "Sample", 11, BLACK, "middle")
    svg.save(FIGURES / "Figure_02_bulk_expression.svg")


def figure_3():
    de = pd.read_csv(RESULTS / "GSE70362_NP_all_DEGs.csv")
    deg = set(de.loc[de["log2FC"].abs().gt(0.5) & de["adj.P"].lt(0.05), "gene"].astype(str))
    mito = set(pd.read_csv(ROOT / "data/genes/mitocarta3_human_symbols.csv")["gene"].astype(str))
    hagr = set(pd.read_csv(ROOT / "data/genes/hagr_union_human_symbols.csv")["gene"].astype(str))
    up_go = pd.read_csv(RESULTS / "enrichment_up_DEGs_GO_Biological_Process_2025.csv")
    kegg = pd.read_csv(RESULTS / "enrichment_up_DEGs_KEGG_2021_Human.csv")
    network = pd.read_csv(RESULTS / "network/string_network.tsv", sep="\t")
    svg = SVG(1200, 900)
    svg.text(600, 36, "Mitochondrial senescence genes and functional context", 23, BLACK, "middle", "bold")

    # 3A Venn
    x0, y0 = 75, 90
    svg.panel(x0, y0, "A", "Candidate overlaps")
    centers = [(x0 + 180, y0 + 160), (x0 + 290, y0 + 160), (x0 + 235, y0 + 250)]
    for (cx, cy), color in zip(centers, [BLUE, ORANGE, TEAL]):
        svg.circle(cx, cy, 110, color, color, 2, 0.15)
    svg.text(x0 + 105, y0 + 85, "DEGs", 13, BLUE, "middle", "bold")
    svg.text(x0 + 360, y0 + 85, "MitoCarta", 13, ORANGE, "middle", "bold")
    svg.text(x0 + 235, y0 + 375, "HAGR", 13, TEAL, "middle", "bold")
    triple = len(deg & mito & hagr)
    svg.text(x0 + 235, y0 + 198, str(triple), 18, BLACK, "middle", "bold")
    svg.text(x0 + 175, y0 + 155, str(len(deg & mito) - triple), 13, BLACK, "middle")
    svg.text(x0 + 295, y0 + 155, str(len(mito & hagr) - triple), 13, BLACK, "middle")
    svg.text(x0 + 235, y0 + 285, str(len(deg & hagr) - triple), 13, BLACK, "middle")
    svg.text(x0 + 110, y0 + 190, str(len(deg - mito - hagr)), 12, BLACK, "middle")
    svg.text(x0 + 365, y0 + 190, str(len(mito - deg - hagr)), 12, BLACK, "middle")
    svg.text(x0 + 235, y0 + 390, str(len(hagr - deg - mito)), 12, BLACK, "middle")

    # 3B GO bars
    x1, y1, w1 = 560, 90, 560
    svg.panel(x1, y1, "B", "Upregulated GO terms")
    go = up_go.loc[up_go["adjusted_p"] < 0.05].head(7).copy()
    go["score"] = -np.log10(go["adjusted_p"].clip(lower=1e-12))
    max_score = go["score"].max()
    for i, row in enumerate(go.itertuples(index=False)):
        yy = y1 + 45 + i * 31
        svg.line(x1 + 255, yy, x1 + 255 + scale(row.score, 0, max_score, 0, 260), yy, TEAL, 12)
        label = row.term.split(" (GO:")[0]
        svg.text(x1 + 245, yy + 5, label[:45], 10, BLACK, "end")
        svg.text(x1 + 260 + scale(row.score, 0, max_score, 0, 260), yy + 5, f"{row.score:.2f}", 9, BLACK)
    svg.text(x1 + w1 - 10, y1 + 280, "-log10 adjusted P", 11, BLACK, "end")

    # 3C KEGG nominal
    x2, y2, w2 = 75, 500, 490
    svg.panel(x2, y2, "C", "KEGG terms (nominal; none FDR-significant)")
    kg = kegg.head(7).copy()
    kg["score"] = -np.log10(kg["p_value"].clip(lower=1e-12))
    max_score = kg["score"].max()
    for i, row in enumerate(kg.itertuples(index=False)):
        yy = y2 + 45 + i * 31
        svg.line(x2 + 255, yy, x2 + 255 + scale(row.score, 0, max_score, 0, 180), yy, ORANGE, 12)
        svg.text(x2 + 245, yy + 5, row.term[:44], 10, BLACK, "end")
    svg.text(x2 + 460, y2 + 280, "-log10 nominal P", 11, BLACK, "end")

    # 3D STRING network
    x3, y3, w3, h3 = 600, 500, 520, 300
    svg.panel(x3, y3, "D", "STRING interaction network")
    genes = sorted(set(network["preferredName_A"]) | set(network["preferredName_B"]))
    angles = np.linspace(0, 2 * np.pi, len(genes), endpoint=False)
    pos = {
        gene: (
            x3 + w3 / 2 + 180 * math.cos(angles[i]),
            y3 + h3 / 2 + 105 * math.sin(angles[i]),
        )
        for i, gene in enumerate(genes)
    }
    for row in network.itertuples(index=False):
        a, b = pos[row.preferredName_A], pos[row.preferredName_B]
        svg.line(a[0], a[1], b[0], b[1], GREY, 1 + 3 * row.score, opacity=0.7)
    for gene, (cx, cy) in pos.items():
        svg.circle(cx, cy, 15, MAGENTA if gene == "SOD2" else BLUE, BLACK, 1)
        svg.text(cx, cy - 21, gene, 10.5, BLACK, "middle", "bold")
    svg.text(x3 + 8, y3 + h3 - 2, "Edges: STRING score ≥0.40", 10, BLACK)
    svg.save(FIGURES / "Figure_03_gene_overlap_enrichment_PPI.svg")


def figure_4():
    meta = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
    meta = meta.loc[meta["dataset"].eq("GSE70362-NP")].set_index("gsm")
    expr = pd.read_csv(RESULTS / "GSE70362_NP_expression_log2.csv.gz", index_col=0)
    genes = pd.read_csv(RESULTS / "mitocarta_hagr_overlap.csv")["gene"].astype(str)
    common = genes.loc[genes.isin(expr.index)].tolist()
    x = expr.loc[common, meta.index].T.astype(float)
    y = meta["group"].str.startswith("High").astype(int).to_numpy()
    z = StandardScaler().fit_transform(x)
    svg = SVG(1200, 920)
    svg.text(600, 36, "Feature selection and classification instability", 23, BLACK, "middle", "bold")

    # LASSO paths
    x0, y0, w0, h0 = 70, 95, 330, 270
    svg.panel(x0, y0, "A", "LASSO coefficient paths")
    cs = np.logspace(-2.2, 0.2, 12)
    paths = []
    for c in cs:
        model = LogisticRegression(l1_ratio=1, solver="liblinear", C=c, class_weight="balanced", max_iter=10000)
        model.fit(z, y)
        paths.append(model.coef_[0])
    paths = np.asarray(paths)
    top_idx = np.argsort(np.max(np.abs(paths), axis=0))[-10:]
    max_abs = np.max(np.abs(paths[:, top_idx]))
    for j, idx in enumerate(top_idx):
        points = []
        for i, c in enumerate(cs):
            px = scale(np.log10(c), np.log10(cs).min(), np.log10(cs).max(), x0 + 35, x0 + w0 - 10)
            py = scale(paths[i, idx], -max_abs, max_abs, y0 + h0 - 30, y0 + 20)
            points.append((px, py))
        svg.polyline(points, CATEGORICAL[j % len(CATEGORICAL)], 1.4)
        if j < 5:
            svg.text(
                points[-1][0] + 4,
                points[-1][1] + (j - 2) * 8,
                common[idx],
                7.5,
                CATEGORICAL[j % len(CATEGORICAL)],
            )
    svg.line(x0 + 35, y0 + 20 + h0 - 30, x0 + w0 - 10, y0 + 20 + h0 - 30, BLACK)
    svg.text(x0 + w0 / 2, y0 + h0 + 20, "log10(C)", 11, BLACK, "middle")

    # RF importance
    x1, y1, w1, h1 = 450, 95, 300, 270
    svg.panel(x1, y1, "B", "Random forest importance")
    forest = RandomForestClassifier(n_estimators=600, max_depth=3, min_samples_leaf=3, class_weight="balanced", random_state=20261201)
    forest.fit(z, y)
    imp = pd.Series(forest.feature_importances_, index=common).sort_values(ascending=False).head(10)
    max_imp = imp.max()
    for i, (gene, value) in enumerate(imp.items()):
        yy = y1 + 35 + i * 21
        svg.line(x1 + 75, yy, x1 + 75 + scale(value, 0, max_imp, 0, 190), yy, BLUE, 10)
        svg.text(x1 + 69, yy + 4, gene, 9, BLACK, "end")
    svg.text(x1 + 275, y1 + 260, "Mean decrease in impurity", 10, BLACK, "end")

    # SVM RFE ranking
    x2, y2, w2, h2 = 800, 95, 320, 270
    svg.panel(x2, y2, "C", "SVM-RFE ranking")
    selector = RFECV(
        LinearSVC(C=0.1, class_weight="balanced", max_iter=20000, random_state=20261201),
        min_features_to_select=5, step=2, scoring="roc_auc",
        cv=StratifiedKFold(3, shuffle=True, random_state=20261201),
    )
    selector.fit(z, y)
    n_features = selector.cv_results_["n_features"]
    mean_scores = selector.cv_results_["mean_test_score"]
    score_min, score_max = np.nanmin(mean_scores), np.nanmax(mean_scores)
    points = [
        (
            scale(nf, min(n_features), max(n_features), x2 + 75, x2 + 280),
            scale(score, score_min, score_max, y2 + h2 - 40, y2 + 35),
        )
        for nf, score in zip(n_features, mean_scores)
    ]
    svg.polyline(points, TEAL, 2)
    best_index = int(np.nanargmax(mean_scores))
    svg.circle(points[best_index][0], points[best_index][1], 5.5, ORANGE, BLACK, 0.8)
    svg.text(points[best_index][0] + 6, points[best_index][1] - 7, f"best n={selector.n_features_}", 8.5, ORANGE)
    svg.line(x2 + 75, y2 + 35 + h2 - 40, x2 + 280, y2 + 35 + h2 - 40, BLACK)
    svg.text((x2 + 75 + x2 + 280) / 2, y2 + 270, "Number of retained genes", 9.5, BLACK, "middle")
    svg.text(x2 + 65, y2 + 155, "Mean CV AUC", 9.5, BLACK, "middle", rotate=-90)

    # Three-set overlap
    x3, y3 = 80, 455
    svg.panel(x3, y3, "D", "Three-algorithm overlap")
    lasso = pd.read_csv(RESULTS / "ML_feature_selection.csv")
    lasso_genes = set(lasso.loc[lasso["lasso_top10"].astype(str).str.lower().eq("true"), "gene"])
    rf_genes = set(lasso.loc[lasso["random_forest_top10"].astype(str).str.lower().eq("true"), "gene"])
    svm_genes = set(lasso.loc[lasso["svm_rfe"].astype(str).str.lower().eq("true"), "gene"])
    centers = [(x3 + 130, y3 + 130), (x3 + 245, y3 + 130), (x3 + 188, y3 + 225)]
    for (cx, cy), color in zip(centers, [BLUE, ORANGE, TEAL]):
        svg.circle(cx, cy, 92, color, color, 1.8, 0.16)
    svg.text(x3 + 70, y3 + 55, "LASSO", 12, BLUE, "middle", "bold")
    svg.text(x3 + 305, y3 + 55, "RF", 12, ORANGE, "middle", "bold")
    svg.text(x3 + 188, y3 + 335, "SVM-RFE", 12, TEAL, "middle", "bold")
    svg.text(x3 + 188, y3 + 178, str(len(lasso_genes & rf_genes & svm_genes)), 17, BLACK, "middle", "bold")

    # ROC
    x4, y4, w4, h4 = 470, 455, 640, 300
    svg.panel(x4, y4, "E", "Discovery and external ROC")
    scores = pd.read_csv(RESULTS / "ML_sample_scores.csv")
    disc = scores.loc[scores["dataset"].eq("GSE70362-NP")]
    ext = scores.loc[scores["dataset"].eq("GSE186542")]
    draw_roc(svg, x4 + 40, y4 + 25, w4 - 80, h4 - 70, disc["group"].str.startswith("High").astype(int), disc["score"], BLUE, "Discovery apparent")
    draw_roc(svg, x4 + 40, y4 + 25, w4 - 80, h4 - 70, ext["group"].str.startswith("High").astype(int), ext["score"], RED, "External validation")
    svg.text(x4 + 40 + (w4 - 80) / 2, y4 + 292, "False-positive rate", 11, BLACK, "middle")
    svg.text(x4 + 22, y4 + 160, "True-positive rate", 11, BLACK, "middle", rotate=-90)
    svg.save(FIGURES / "Figure_04_machine_learning.svg")


def figure_5():
    meta = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
    disc_meta = meta.loc[meta["dataset"].eq("GSE70362-NP")].copy()
    ext_meta = meta.loc[meta["dataset"].eq("GSE186542")].copy()
    ext_meta["count_column"] = [
        "NP_control_1_count", "NP_control_2_count", "NP_control_3_count",
        "NP_degenerated_1_count", "NP_degenerated_2_count", "NP_degenerated_3_count",
    ]
    disc_expr = pd.read_csv(RESULTS / "GSE70362_NP_expression_log2.csv.gz", index_col=0)
    ext_expr = pd.read_csv(RESULTS / "GSE186542_expression_log2CPM.csv.gz", index_col=0)
    scores = pd.read_csv(RESULTS / "ML_sample_scores.csv")
    performance = pd.read_csv(RESULTS / "ML_model_performance.csv")
    selected = ["ARG2", "DHRS2", "NBR1", "PYCR1", "SOD2", "UCP3"]
    svg = SVG(1200, 900)
    svg.text(600, 36, "External validation of the exploratory classifier", 23, BLACK, "middle", "bold")

    # 5A external gene boxplots
    x0, y0, w0, h0 = 70, 100, 560, 300
    svg.panel(x0, y0, "A", "GSE186542 gene-wise standardized expression")
    groups, labels = [], []
    all_values = []
    for gene in selected:
        high = ext_expr.loc[gene, ext_meta.loc[ext_meta["group"].str.startswith("High"), "count_column"]].astype(float)
        low = ext_expr.loc[gene, ext_meta.loc[ext_meta["group"].str.startswith("Low"), "count_column"]].astype(float)
        all_gene = pd.concat([high, low])
        gene_mean = all_gene.mean()
        gene_sd = all_gene.std(ddof=0)
        if gene_sd == 0:
            gene_sd = 1
        high = (high - gene_mean) / gene_sd
        low = (low - gene_mean) / gene_sd
        groups.extend([high.to_numpy(), low.to_numpy()])
        labels.extend([gene + "\nHigh", gene + "\nLow"])
        all_values.extend(high.tolist() + low.tolist())
    ymin, ymax = min(all_values), max(all_values)
    colors = [ORANGE, BLUE] * len(selected)
    draw_boxplot(svg, x0 + 35, y0 + 30, w0 - 50, h0 - 75, groups, labels, ymin, ymax, colors)

    # 5B ROC
    x1, y1, w1, h1 = 680, 100, 440, 300
    svg.panel(x1, y1, "B", "GSE186542 ROC")
    ext = scores.loc[scores["dataset"].eq("GSE186542")]
    draw_roc(svg, x1 + 40, y1 + 25, w1 - 70, h1 - 65, ext["group"].str.startswith("High").astype(int), ext["score"], RED, "External AUC = 0.444")
    svg.text(x1 + 40 + (w1 - 70) / 2, y1 + 285, "False-positive rate", 11, BLACK, "middle")
    svg.text(x1 + 22, y1 + 160, "True-positive rate", 11, BLACK, "middle", rotate=-90)

    # 5C AUC summary
    x2, y2, w2, h2 = 70, 510, 480, 270
    svg.panel(x2, y2, "C", "AUC under different validation designs")
    values = [
        ("Apparent", performance.iloc[0]["discovery_apparent_AUC"], BLUE),
        ("Repeated CV", performance.iloc[0]["discovery_repeated_CV_AUC"], CYAN),
        ("Grouped nested", pd.read_csv(RESULTS / "ML_grouped_nested_performance.csv").iloc[0]["auc_mean"], ORANGE),
        ("External", performance.iloc[0]["validation_AUC_within_dataset_z"], RED),
    ]
    for i, (label, value, color) in enumerate(values):
        yy = y2 + 45 + i * 49
        svg.text(x2 + 125, yy + 5, label, 11, BLACK, "end")
        svg.line(x2 + 140, yy, x2 + 140 + 260 * float(value), yy, color, 18)
        svg.text(x2 + 145 + 260 * float(value), yy + 5, f"{float(value):.3f}", 11, BLACK)
    svg.line(x2 + 140 + 130, y2 + 25, x2 + 140 + 130, y2 + 245, GREY, 1, dash="5 5")
    svg.text(x2 + 270, y2 + 20, "chance", 9, GREY, "middle")
    svg.text(x2 + 20, y2 + 265, "AUC", 10, BLACK)

    # 5D calibration
    x3, y3, w3, h3 = 660, 510, 460, 270
    svg.panel(x3, y3, "D", "Exploratory calibration")
    for dataset, color, label in [("GSE70362-NP", BLUE, "Discovery"), ("GSE186542", RED, "External")]:
        frame = scores.loc[scores["dataset"].eq(dataset)].copy()
        frame["truth"] = frame["group"].str.startswith("High").astype(int)
        frame["bin"] = pd.qcut(frame["score"].rank(method="first"), q=min(4, len(frame)), labels=False)
        cal = frame.groupby("bin").agg(pred=("score", "mean"), obs=("truth", "mean")).reset_index()
        points = [
            (scale(row.pred, 0, 1, x3 + 40, x3 + w3 - 20), scale(row.obs, 0, 1, y3 + h3 - 50, y3 + 25))
            for row in cal.itertuples(index=False)
        ]
        svg.polyline(points, color, 2.2)
        for px, py in points:
            svg.circle(px, py, 5, color, BLACK, 0.6)
        svg.text(x3 + 55, y3 + 50 if label == "Discovery" else y3 + 70, label, 11, color)
    svg.line(x3 + 40, y3 + h3 - 50, x3 + w3 - 20, y3 + 25, GREY, 1, dash="5 5")
    svg.text(x3 + 40 + (w3 - 60) / 2, y3 + 248, "Predicted probability", 11, BLACK, "middle")
    svg.text(x3 + 20, y3 + 150, "Observed proportion", 11, BLACK, "middle", rotate=-90)
    svg.save(FIGURES / "Figure_05_external_validation.svg")


def figure_6():
    fractions = pd.read_csv(RESULTS / "immune_NNLS_fractions.csv", index_col="gsm")
    tests = pd.read_csv(RESULTS / "immune_NNLS_group_tests.csv")
    meta = pd.read_csv(RESULTS / "bulk_sample_metadata.csv")
    meta = meta.loc[meta["dataset"].eq("GSE70362-NP")].set_index("gsm")
    expr = pd.read_csv(RESULTS / "GSE70362_NP_expression_log2.csv.gz", index_col=0)
    ordered = meta.sort_values(["group", "sample_title"]).index
    fractions = fractions.loc[ordered]
    svg = SVG(1200, 920)
    svg.text(600, 36, "Exploratory LM22 immune infiltration", 23, BLACK, "middle", "bold")

    # Aggregate for readable stacked bars
    groups = {
        "Lymphoid": [c for c in fractions.columns if any(t in c for t in ["B cells", "T cells", "NK cells", "Plasma"])],
        "Myeloid": [c for c in fractions.columns if any(t in c for t in ["Monocytes", "Macrophages", "Dendritic", "Neutrophils"])],
        "Mast/eosinophil": [c for c in fractions.columns if any(t in c for t in ["Mast", "Eosinophils"])],
    }
    aggregated = pd.DataFrame({name: fractions[cols].sum(axis=1) for name, cols in groups.items()})
    aggregated["Other"] = 1 - aggregated.sum(axis=1)

    x0, y0, w0, h0 = 70, 100, 520, 300
    svg.panel(x0, y0, "A", "Immune composition by sample")
    bar_w = (w0 - 70) / len(aggregated)
    for idx, sample in enumerate(aggregated.index):
        cumulative = 0.0
        plot_height = h0 - 60
        bottom = y0 + 20 + plot_height
        for j, category in enumerate(aggregated.columns):
            value = float(aggregated.loc[sample, category])
            height = value * plot_height
            svg.rect(
                x0 + 60 + idx * bar_w,
                bottom - (cumulative + value) * plot_height,
                bar_w * 0.82,
                height,
                CATEGORICAL[j],
                WHITE,
                0.4,
                opacity=0.9,
            )
            cumulative += value
    for j, category in enumerate(aggregated.columns):
        svg.rect(x0 + 30 + j * 105, y0 + h0 + 18, 11, 11, CATEGORICAL[j], WHITE, 0.5)
        svg.text(x0 + 46 + j * 105, y0 + h0 + 27, category, 7.5, BLACK)
    svg.text(x0 + 60, y0 + h0 - 3, "Low grade", 10, BLUE)
    svg.text(x0 + 60 + bar_w * (meta["group"].str.startswith("High").sum()), y0 + h0 - 3, "High grade", 10, ORANGE)
    svg.text(x0 + 60 + (w0 - 70) / 2, y0 + h0 + 48, "Samples ordered by group", 10, BLACK, "middle")

    # 6B differences
    x1, y1, w1, h1 = 650, 100, 470, 300
    svg.panel(x1, y1, "B", "Top group differences")
    top = tests.sort_values("p").head(8)
    max_abs = max(abs(top["difference_high_minus_low"]).max(), 0.01)
    zero_y = y1 + 155
    width = (w1 - 40) / len(top)
    for i, row in enumerate(top.itertuples(index=False)):
        xx = x1 + 25 + i * width + width / 2
        height = 110 * float(row.difference_high_minus_low) / max_abs
        svg.line(xx, zero_y, xx, zero_y - height, ORANGE if height > 0 else BLUE, 16)
        svg.text(
            xx,
            zero_y + 20,
            row.cell_type.replace("T cells ", "T ").replace("Macrophages ", "Mac ")[:16],
            8,
            BLACK,
            "middle",
            rotate=-45,
        )
        svg.text(
            xx,
            zero_y - height - (6 if height >= 0 else 12),
            f"{row.difference_high_minus_low:.2f}",
            7.5,
            BLACK,
            "middle",
        )
    svg.line(x1 + 20, zero_y, x1 + w1 - 10, zero_y, GREY, 1)
    svg.text(x1 + 320, y1 + 290, "High − low proportion", 9.5, BLACK, "middle")

    # 6C correlation heatmap
    selected_cells = tests.sort_values("p").head(8)["cell_type"].tolist()
    corr_cols = selected_cells + ["SOD2"]
    matrix = pd.DataFrame(index=corr_cols, columns=corr_cols, dtype=float)
    data = fractions[selected_cells].copy()
    data["SOD2"] = expr.loc["SOD2", data.index].astype(float)
    corr = data.corr(method="pearson")
    x2, y2, w2, h2 = 70, 510, 520, 300
    svg.panel(x2, y2, "C", "Fraction-SOD2 correlation")
    cw = (w2 - 150) / len(corr)
    ch = (h2 - 70) / len(corr)
    for i, row_name in enumerate(corr.index):
        for j, col_name in enumerate(corr.columns):
            value = corr.loc[row_name, col_name]
            if value >= 0:
                color = f"rgb({int(247-value*29)},{int(247-value*27)},{int(247-value*12)})"
            else:
                color = f"rgb({int(247+value*214)},{int(247+value*145)},{int(247+value*106)})"
            svg.rect(x2 + 130 + j * cw, y2 + 18 + i * ch, cw, ch, color, WHITE, 0.5)
            svg.text(x2 + 130 + j * cw + cw / 2, y2 + 18 + i * ch + ch * 0.65, f"{value:.1f}", 8, BLACK, "middle")
        svg.text(x2 + 124, y2 + 18 + i * ch + ch * 0.65, row_name[:18], 8, BLACK, "end")
    svg.text(x2 + 130 + (w2 - 150) / 2, y2 + h2 - 8, "Pearson r", 10, BLACK, "middle")

    # 6D scatter
    x3, y3, w3, h3 = 650, 510, 470, 300
    svg.panel(x3, y3, "D", "SOD2 and Tfh fraction")
    sod = expr.loc["SOD2", data.index].astype(float).to_numpy()
    tfh = data["T cells follicular helper"].to_numpy()
    xmin, xmax = sod.min(), sod.max()
    ymin, ymax = tfh.min(), tfh.max()
    for i, sample in enumerate(data.index):
        cx = scale(sod[i], xmin, xmax, x3 + 50, x3 + w3 - 30)
        cy = scale(tfh[i], ymin, ymax, y3 + h3 - 55, y3 + 25)
        svg.circle(cx, cy, 6, ORANGE if meta.loc[sample, "group"].startswith("High") else BLUE, BLACK, 0.7)
    svg.text(x3 + 40 + (w3 - 70) / 2, y3 + 285, "SOD2 log2 expression", 10, BLACK, "middle")
    svg.text(x3 + 20, y3 + 155, "Tfh fraction", 10, BLACK, "middle", rotate=-90)
    svg.save(FIGURES / "Figure_06_immune_infiltration.svg")


def draw_violin(svg, x, y, w, h, values, color):
    kde = gaussian_kde(values)
    ys = np.linspace(np.min(values), np.max(values), 60)
    density = kde(ys)
    density = density / density.max() * (w / 2)
    right = [(x + d, scale(v, np.min(values), np.max(values), y + h, y)) for d, v in zip(density, ys)]
    left = [(x - d, yy) for d, yy in reversed(right)]
    svg.polygon(right + left, color, BLACK, 0.8, opacity=0.55)


def figure_7():
    cells = pd.read_csv(RESULTS / "singlecell_targeted_cells.csv.gz")
    feature_cols = [column for column in cells.columns if column.endswith("_normalized")]
    x = StandardScaler().fit_transform(
        cells[feature_cols].fillna(0).to_numpy(dtype=float)
    )
    coords = PCA(n_components=2, random_state=20261201).fit_transform(x)
    xmin, xmax = np.quantile(coords[:, 0], [0.01, 0.99])
    ymin, ymax = np.quantile(coords[:, 1], [0.01, 0.99])
    svg = SVG(1200, 930)
    svg.text(600, 36, "Targeted single-cell localization in GSE165722", 23, BLACK, "middle", "bold")

    def map_point(px, py, x0, y0, w, h):
        return (
            scale(np.clip(px, xmin, xmax), xmin, xmax, x0, x0 + w),
            scale(np.clip(py, ymin, ymax), ymin, ymax, y0 + h, y0),
        )

    # 7A cell-state projection
    x0, y0, w0, h0 = 70, 100, 520, 300
    svg.panel(x0, y0, "A", "Marker-space PCA projection")
    sample_indices = np.arange(len(cells))
    if len(sample_indices) > 9000:
        sample_indices = np.random.default_rng(1).choice(sample_indices, 9000, replace=False)
    for i in sample_indices:
        cx, cy = map_point(coords[i, 0], coords[i, 1], x0 + 20, y0 + 20, w0 - 40, h0 - 55)
        if bool(cells.iloc[i]["immune_like"]):
            color = ORANGE
        elif bool(cells.iloc[i]["NP_like"]):
            color = BLUE
        else:
            color = GREY
        svg.circle(cx, cy, 1.7, color, color, 0.2, 0.55)
    svg.text(x0 + w0 - 15, y0 + 30, "NP-like", 10, BLUE, "end")
    svg.text(x0 + w0 - 15, y0 + 47, "Immune-like", 10, ORANGE, "end")
    svg.text(x0 + w0 - 15, y0 + 64, "Other", 10, GREY, "end")
    svg.text(x0 + 20 + (w0 - 40) / 2, y0 + 286, "PCA 1", 10, BLACK, "middle")
    svg.text(x0 + 8, y0 + 155, "PCA 2", 10, BLACK, "middle", rotate=-90)

    # 7B SOD2 feature map
    x1, y1, w1, h1 = 650, 100, 470, 300
    svg.panel(x1, y1, "B", "SOD2 expression feature map")
    sod_values = cells["SOD2_normalized"].to_numpy()
    vmax = np.quantile(sod_values, 0.99)
    order = np.argsort(sod_values[sample_indices])
    for i in sample_indices[order]:
        cx, cy = map_point(coords[i, 0], coords[i, 1], x1 + 20, y1 + 20, w1 - 40, h1 - 55)
        idx = int(np.clip(sod_values[i] / vmax * (len(VIRIDIS) - 1), 0, len(VIRIDIS) - 1))
        svg.circle(cx, cy, 1.8, VIRIDIS[idx], VIRIDIS[idx], 0.2, 0.75)
    svg.text(x1 + 20 + (w1 - 40) / 2, y1 + 286, "PCA 1", 10, BLACK, "middle")
    svg.text(x1 + 8, y1 + 155, "PCA 2", 10, BLACK, "middle", rotate=-90)
    svg.text(x1 + w1 - 15, y1 + 35, "High SOD2", 10, RED, "end")

    # 7C violins
    x2, y2, w2, h2 = 70, 530, 500, 300
    svg.panel(x2, y2, "C", "SOD2 in NP-like and immune-like cells")
    subsets = [
        ("M NP-like", cells.loc[cells["NP_like"] & cells["group"].eq("M"), "SOD2_normalized"].to_numpy(), BLUE),
        ("S NP-like", cells.loc[cells["NP_like"] & cells["group"].eq("S"), "SOD2_normalized"].to_numpy(), CYAN),
        ("M immune", cells.loc[cells["immune_like"] & cells["group"].eq("M"), "SOD2_normalized"].to_numpy(), ORANGE),
        ("S immune", cells.loc[cells["immune_like"] & cells["group"].eq("S"), "SOD2_normalized"].to_numpy(), RED),
    ]
    for i, (label, values, color) in enumerate(subsets):
        cx = x2 + 80 + i * 100
        draw_violin(svg, cx, y2 + 25, 70, h2 - 80, values, color)
        svg.circle(cx, scale(np.median(values), 0, 8, y2 + h2 - 55, y2 + 25), 3, WHITE, BLACK, 0.7)
        svg.text(cx, y2 + h2 - 25, label, 10, BLACK, "middle", rotate=-25)
    for tick in [0, 2, 4, 6, 8]:
        ty = scale(tick, 0, 8, y2 + h2 - 55, y2 + 25)
        svg.line(x2 + 35, ty, x2 + 40, ty, BLACK, 0.8)
        svg.text(x2 + 30, ty + 3, str(tick), 8, BLACK, "end")
    svg.text(x2 + 15, y2 + 170, "log1p normalized expression", 10, BLACK, "middle", rotate=-90)

    # 7D proportions
    x3, y3, w3, h3 = 630, 530, 490, 300
    svg.panel(x3, y3, "D", "Cell-state composition by sample")
    sample_summary = []
    for sample, frame in cells.groupby("sample"):
        group = frame["group"].iloc[0]
        sample_summary.append((sample, group, frame["NP_like"].mean(), frame["immune_like"].mean(), (~(frame["NP_like"] | frame["immune_like"])).mean()))
    sample_summary.sort(key=lambda row: (row[1], row[0]))
    bar_w = (w3 - 60) / len(sample_summary)
    for i, (sample, group, np_like, immune_like, other) in enumerate(sample_summary):
        values = [np_like, immune_like, other]
        colors = [BLUE, ORANGE, GREY]
        bottom = y3 + h3 - 55
        for value, color in zip(values, colors):
            height = value * (h3 - 90)
            bottom -= height
            svg.rect(x3 + 40 + i * bar_w, bottom, bar_w * 0.8, height, color, WHITE, 0.4)
        svg.text(x3 + 40 + i * bar_w + bar_w * 0.4, y3 + h3 - 32, sample.replace("Sample", "S"), 9, BLACK, "middle")
    svg.text(x3 + 40 + (w3 - 60) / 2, y3 + h3 - 10, "Sample", 10, BLACK, "middle")
    svg.text(x3 + 10, y3 + 170, "Cell proportion", 10, BLACK, "middle", rotate=-90)
    svg.rect(x3 + 325, y3 + 22, 11, 11, BLUE, WHITE, 0.5)
    svg.text(x3 + 341, y3 + 32, "NP-like", 8, BLACK)
    svg.rect(x3 + 395, y3 + 22, 11, 11, ORANGE, WHITE, 0.5)
    svg.text(x3 + 411, y3 + 32, "Immune", 8, BLACK)
    svg.rect(x3 + 455, y3 + 22, 11, 11, GREY, WHITE, 0.5)
    svg.text(x3 + 471, y3 + 32, "Other", 8, BLACK)
    svg.save(FIGURES / "Figure_07_singlecell_localization.svg")


def figure_8():
    data = pd.read_csv(RESULTS / "eqtlgen_rdat_summary.csv")
    data["mlog"] = np.minimum(
        -np.log10(data["top_snp_p"].clip(lower=1e-300)).replace([np.inf, -np.inf], np.nan),
        50,
    )
    data.loc[~data["file_present"], "mlog"] = 0
    data = data.sort_values("mlog", ascending=True)
    svg = SVG(1200, 760)
    svg.text(600, 36, "Conditional Mendelian randomization feasibility audit", 23, BLACK, "middle", "bold")

    x0, y0, w0, h0 = 90, 95, 690, 540
    svg.panel(x0, y0, "A", "Top-SNP significance in eQTLGen-derived models")
    threshold = -np.log10(5e-8)
    max_value = max(data["mlog"].max(), threshold) * 1.08
    for i, row in enumerate(data.itertuples(index=False)):
        yy = y0 + 35 + i * 34
        value = 0 if pd.isna(row.mlog) else float(row.mlog)
        color = RED if value >= threshold else ORANGE if value > 0 else GREY
        svg.line(x0 + 140, yy, x0 + 140 + scale(value, 0, max_value, 0, 460), yy, GREY, 2)
        svg.circle(x0 + 140 + scale(value, 0, max_value, 0, 460), yy, 7, color, BLACK, 0.7)
        svg.text(x0 + 132, yy + 4, row.gene, 10, BLACK, "end")
        value_label = (
            "missing"
            if not row.file_present
            else ">50"
            if value >= 50
            else f"{value:.1f}"
        )
        svg.text(
            x0 + 148 + scale(value, 0, max_value, 0, 460),
            yy + 4,
            value_label,
            8,
            BLACK,
        )
    threshold_x = x0 + 140 + scale(threshold, 0, max_value, 0, 460)
    svg.line(threshold_x, y0 + 20, threshold_x, y0 + 495, RED, 1.2, dash="6 5")
    svg.text(threshold_x + 5, y0 + 20, "P = 5×10⁻⁸", 10, RED)
    svg.text(x0 + 410, y0 + 545, "-log10 top-SNP P", 11, BLACK, "middle")

    x1, y1, w1, h1 = 830, 95, 290, 540
    svg.panel(x1, y1, "B", "MR execution gate")
    stages = [
        ("Final candidate genes", 14, BLUE),
        ("eQTLGen model files", int(data["file_present"].sum()), TEAL),
        ("Top SNP P<5×10⁻⁸", int((data["top_snp_p"] < 5e-8).sum()), ORANGE),
        ("Complete MR-ready data", 0, RED),
        ("Formal MR analyses", 0, GREY),
    ]
    for i, (label, value, color) in enumerate(stages):
        yy = y1 + 55 + i * 83
        svg.text(x1, yy, label, 11, BLACK)
        svg.rect(x1, yy + 14, 260, 18, "#EEEEEE", "#DDDDDD", 0.5, 8)
        svg.rect(x1, yy + 14, 260 * value / 14, 18, color, color, 0, 8)
        svg.text(x1 + 265, yy + 28, str(value), 11, BLACK)
    svg.text(x1, y1 + 485, "Formal MR not executed:", 11, RED, weight="bold")
    svg.text(x1, y1 + 505, "SNP beta/SE, alleles and", 10, RED)
    svg.text(x1, y1 + 523, "F-statistics unavailable.", 10, RED)
    svg.save(FIGURES / "Figure_08_MR_feasibility.svg")


if __name__ == "__main__":
    figure_1()
    figure_2()
    figure_3()
    figure_4()
    figure_5()
    figure_6()
    figure_7()
    figure_8()
    print("Generated:", len(list(FIGURES.glob("*.svg"))), "SVG figures")
