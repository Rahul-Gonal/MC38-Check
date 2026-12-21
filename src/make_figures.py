#!/usr/bin/env python3
"""Generate publication-ready SVG and high-DPI PNG figures in reports/figures/
from data/pilot_audit_results.json and data/pilot_classifications.csv.
"""

from __future__ import annotations

from decimal import Decimal, ROUND_HALF_UP
import html
import json
import math
from pathlib import Path
from typing import Any

from playwright.sync_api import sync_playwright

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data"
FIG_DIR = ROOT / "reports" / "figures"


def fmt_pct_half_up(num: int, den: int) -> str:
    if den <= 0:
        return "0.0%"
    val = (Decimal(num) * Decimal(100)) / Decimal(den)
    return f"{val.quantize(Decimal('0.1'), rounding=ROUND_HALF_UP)}%"


def svg_to_png(svg_path: Path, png_path: Path, width: int, height: int, scale: int = 2) -> None:
    svg_content = svg_path.read_text(encoding="utf-8")
    html_doc = f"""<!DOCTYPE html>
<html><head><meta charset="utf-8">
<style>
  html, body {{ margin: 0; padding: 0; background: white; width: {width}px; height: {height}px; overflow: hidden; }}
</style></head>
<body>{svg_content}</body></html>"""
    with sync_playwright() as p:
        browser = p.chromium.launch()
        page = browser.new_page(viewport={"width": width, "height": height}, device_scale_factor=scale)
        page.set_content(html_doc)
        page.screenshot(path=str(png_path))
        browser.close()


def make_fig1_spectra(audit: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 1: C>A vs C>T mutational spectrum shares (Clonal Group-Private vs All High-VAF) with Wilson 95% CIs."""
    w, h = 980, 500
    pad_l, pad_r, pad_t, pad_b = 85, 35, 85, 110
    plot_w = w - pad_l - pad_r
    plot_h = h - pad_t - pad_b

    spec_all = audit["audit2_spectra"]
    spec_clonal = audit.get("audit2_clonal_spectra", {})
    present: list[tuple[str, dict[str, Any], str]] = []
    for k, lbl in [("A", "Tumor A\n(Clonal)"), ("B", "Tumor B\n(Clonal)"), ("Fourth", "Fourth Tumor\n(Clonal)")]:
        if k in spec_clonal and spec_clonal[k]["unique_snvs"] > 0:
            present.append((lbl, spec_clonal[k], "clonal"))
    for k, lbl in [("Fourth", "Fourth Tumor\n(All Slice SNVs)"), ("CC531_DMH", "CC531 DMH\n(Rat RefSeq)"), ("CMT93_Control", "CMT-93\n(Control)")]:
        if k in spec_all and spec_all[k]["unique_snvs"] > 0:
            present.append((lbl, spec_all[k], "all"))

    elems: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="Helvetica Neue, Arial, sans-serif">',
        f'<rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="28" text-anchor="middle" font-size="18" font-weight="700" fill="#111827">SBS6 Spectrum Audit: C&gt;A vs. C&gt;T Shares (95% Wilson CIs)</text>',
        f'<text x="{w/2:.1f}" y="50" text-anchor="middle" font-size="11.5" fill="#4b5563">Clonal group-private SNVs (&ge;2 runs, Blood-subtracted) recover MCA-like C&gt;A in A vs. DMH-like C&gt;T in Fourth; all-SNV pools show germline/editing dilution</text>',
    ]

    for pct in (0, 20, 40, 60, 80, 100):
        y = pad_t + plot_h * (1.0 - pct / 100.0)
        elems.append(f'<line x1="{pad_l}" y1="{y:.1f}" x2="{w - pad_r}" y2="{y:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        elems.append(f'<text x="{pad_l - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11" fill="#374151">{pct}%</text>')

    elems.append(f'<line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{pad_t + plot_h}" stroke="#374151" stroke-width="1.5"/>')
    elems.append(f'<line x1="{pad_l}" y1="{pad_t + plot_h}" x2="{w - pad_r}" y2="{pad_t + plot_h}" stroke="#374151" stroke-width="1.5"/>')
    elems.append(f'<text x="24" y="{pad_t + plot_h / 2}" text-anchor="middle" font-size="12" font-weight="600" fill="#111827" transform="rotate(-90 24 {pad_t + plot_h / 2})">Share of Unique SBS6 Variants (%)</text>')

    n_grp = max(1, len(present))
    slot_w = plot_w / n_grp
    bar_w = min(38, slot_w * 0.28)

    # Divider between clonal and all-SNV slices
    n_clonal = sum(1 for _, _, kind in present if kind == "clonal")
    if 0 < n_clonal < len(present):
        x_div = pad_l + slot_w * n_clonal
        elems.append(f'<line x1="{x_div:.1f}" y1="{pad_t}" x2="{x_div:.1f}" y2="{pad_t + plot_h}" stroke="#9ca3af" stroke-dasharray="4 4" stroke-width="1.2"/>')

    for idx, (lbl, entry, kind) in enumerate(present):
        cx = pad_l + slot_w * (idx + 0.5)
        sp = entry["spectrum"]
        n_snv = sp["total_sbs"]
        ca = sp["shares"]["C>A"] * 100.0
        ca_lo, ca_hi = [x * 100.0 for x in sp["c_to_a_share_ci95"]]
        ct = sp["shares"]["C>T"] * 100.0
        ct_lo, ct_hi = [x * 100.0 for x in sp["c_to_t_share_ci95"]]
        cos_val = sp.get("cosine_similarity", 1.0)

        x_ca = cx - bar_w - 3
        y_ca = pad_t + plot_h * (1.0 - ca / 100.0)
        h_ca = plot_h * (ca / 100.0)
        elems.append(f'<rect x="{x_ca:.1f}" y="{y_ca:.1f}" width="{bar_w:.1f}" height="{h_ca:.1f}" fill="#d97706" rx="3"/>')
        y_ca_lo = pad_t + plot_h * (1.0 - ca_lo / 100.0)
        y_ca_hi = pad_t + plot_h * (1.0 - ca_hi / 100.0)
        elems.append(f'<line x1="{x_ca + bar_w/2:.1f}" y1="{y_ca_hi:.1f}" x2="{x_ca + bar_w/2:.1f}" y2="{y_ca_lo:.1f}" stroke="#111827" stroke-width="1.4"/>')
        elems.append(f'<line x1="{x_ca + bar_w/2 - 4:.1f}" y1="{y_ca_hi:.1f}" x2="{x_ca + bar_w/2 + 4:.1f}" y2="{y_ca_hi:.1f}" stroke="#111827" stroke-width="1.4"/>')
        elems.append(f'<line x1="{x_ca + bar_w/2 - 4:.1f}" y1="{y_ca_lo:.1f}" x2="{x_ca + bar_w/2 + 4:.1f}" y2="{y_ca_lo:.1f}" stroke="#111827" stroke-width="1.4"/>')
        ca_cnt = sp["counts"]["C>A"]
        ct_cnt = sp["counts"]["C>T"]
        elems.append(f'<text x="{x_ca + bar_w/2:.1f}" y="{y_ca_hi - 5:.1f}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#92400e">{fmt_pct_half_up(ca_cnt, n_snv)}</text>')

        x_ct = cx + 3
        y_ct = pad_t + plot_h * (1.0 - ct / 100.0)
        h_ct = plot_h * (ct / 100.0)
        elems.append(f'<rect x="{x_ct:.1f}" y="{y_ct:.1f}" width="{bar_w:.1f}" height="{h_ct:.1f}" fill="#2563eb" rx="3"/>')
        y_ct_lo = pad_t + plot_h * (1.0 - ct_lo / 100.0)
        y_ct_hi = pad_t + plot_h * (1.0 - ct_hi / 100.0)
        elems.append(f'<line x1="{x_ct + bar_w/2:.1f}" y1="{y_ct_hi:.1f}" x2="{x_ct + bar_w/2:.1f}" y2="{y_ct_lo:.1f}" stroke="#111827" stroke-width="1.4"/>')
        elems.append(f'<line x1="{x_ct + bar_w/2 - 4:.1f}" y1="{y_ct_hi:.1f}" x2="{x_ct + bar_w/2 + 4:.1f}" y2="{y_ct_hi:.1f}" stroke="#111827" stroke-width="1.4"/>')
        elems.append(f'<line x1="{x_ct + bar_w/2 - 4:.1f}" y1="{y_ct_lo:.1f}" x2="{x_ct + bar_w/2 + 4:.1f}" y2="{y_ct_lo:.1f}" stroke="#111827" stroke-width="1.4"/>')
        elems.append(f'<text x="{x_ct + bar_w/2:.1f}" y="{y_ct_hi - 5:.1f}" text-anchor="middle" font-size="9.5" font-weight="700" fill="#1e40af">{fmt_pct_half_up(ct_cnt, n_snv)}</text>')

        l1, l2 = lbl.split("\n")
        y_lbl = pad_t + plot_h + 18
        elems.append(f'<text x="{cx:.1f}" y="{y_lbl}" text-anchor="middle" font-size="11.5" font-weight="700" fill="#111827">{html.escape(l1)}</text>')
        elems.append(f'<text x="{cx:.1f}" y="{y_lbl + 15}" text-anchor="middle" font-size="10.5" fill="#374151">{html.escape(l2)}</text>')
        elems.append(f'<text x="{cx:.1f}" y="{y_lbl + 31}" text-anchor="middle" font-size="10" fill="#4b5563">n = {n_snv} SNVs</text>')
        cos_lbl = "ref (cos=1.00)" if "CC531" in l1 else f"cos vs CC531={cos_val:.2f}"
        elems.append(f'<text x="{cx:.1f}" y="{y_lbl + 45}" text-anchor="middle" font-size="10" fill="#374151">{cos_lbl}</text>')

    lx, ly = w - 250, 62
    elems.append(f'<rect x="{lx}" y="{ly}" width="13" height="13" fill="#d97706" rx="2"/>')
    elems.append(f'<text x="{lx + 18}" y="{ly + 11}" font-size="11" fill="#111827">C&gt;A (MCA-like)</text>')
    elems.append(f'<rect x="{lx + 120}" y="{ly}" width="13" height="13" fill="#2563eb" rx="2"/>')
    elems.append(f'<text x="{lx + 138}" y="{ly + 11}" font-size="11" fill="#111827">C&gt;T (DMH-like)</text>')

    elems.append("</svg>")
    svg_p = FIG_DIR / "fig1_mutational_spectra.svg"
    png_p = FIG_DIR / "fig1_mutational_spectra.png"
    svg_p.write_text("\n".join(elems), encoding="utf-8")
    svg_to_png(svg_p, png_p, w, h)
    return svg_p, png_p


def color_ramp(val_log2: float, vmin: float = -6.0, vmax: float = 2.0) -> str:
    t = max(0.0, min(1.0, (val_log2 - vmin) / (vmax - vmin)))
    # Clean blue-white-amber/crimson perceptual ramp
    if t < 0.5:
        u = t * 2.0
        r = int(24 + (248 - 24) * u)
        g = int(78 + (250 - 78) * u)
        b = int(159 + (252 - 159) * u)
    else:
        u = (t - 0.5) * 2.0
        r = int(248 + (185 - 248) * u)
        g = int(250 + (28 - 250) * u)
        b = int(252 + (28 - 252) * u)
    return f"rgb({r},{g},{b})"


def make_fig2_expression(audit: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 2: Unbiased 17-gene intestinal vs mesenchymal/sarcoma expression heatmap."""
    expr = audit["audit3_expression"]
    col_order = [
        ("A", "Tumor A"),
        ("B", "Tumor B"),
        ("C", "Tumor C"),
        ("Fourth_Study1", "Fourth (2021)"),
        ("Fourth_Study2", "Fourth (2026)"),
        ("CMT93_Control", "CMT-93 Ctrl"),
        ("Unassigned_Mouse", "Unassigned"),
    ]
    cols = [(k, lbl) for k, lbl in col_order if k in expr]

    genes = [
        ("Epcam", "Intestinal"),
        ("Gpa33", "Intestinal"),
        ("Axin2", "Intestinal"),
        ("Vil1", "Intestinal"),
        ("Cdh17", "Intestinal"),
        ("Lgals4", "Intestinal"),
        ("Hnf4a", "Intestinal"),
        ("Col1a1", "Mesenchymal"),
        ("Col1a2", "Mesenchymal"),
        ("Vim", "Mesenchymal"),
        ("Fn1", "Mesenchymal"),
        ("Thy1", "Mesenchymal"),
        ("Dcn", "Mesenchymal"),
        ("Actb", "Housekeeping"),
        ("Gapdh", "Housekeeping"),
        ("Hprt", "Housekeeping"),
        ("Rpl13a", "Housekeeping"),
    ]

    cell_w, cell_h = 98, 28
    pad_l, pad_r, pad_t, pad_b = 185, 60, 105, 85
    w = pad_l + len(cols) * cell_w + pad_r
    h = pad_t + len(genes) * cell_h + pad_b

    elems: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="Helvetica Neue, Arial, sans-serif">',
        f'<rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="30" text-anchor="middle" font-size="17" font-weight="700" fill="#111827">Non-Circular 17-Gene Expression Audit (Normalized to Housekeeping Median)</text>',
        f'<text x="{w/2:.1f}" y="52" text-anchor="middle" font-size="11.5" fill="#4b5563">Values show ratio to housekeeping median KPM; shading shows log2(HK_ratio + 0.015)</text>',
    ]

    # Column headers
    for ci, (ck, clbl) in enumerate(cols):
        cx = pad_l + ci * cell_w + cell_w / 2
        n_runs = expr[ck]["n_runs"]
        elems.append(f'<text x="{cx:.1f}" y="{pad_t - 24}" text-anchor="middle" font-size="12" font-weight="700" fill="#111827">{html.escape(clbl)}</text>')
        elems.append(f'<text x="{cx:.1f}" y="{pad_t - 9}" text-anchor="middle" font-size="10.5" fill="#4b5563">(n={n_runs})</text>')

    # Rows
    prev_cat = None
    for ri, (gene, cat) in enumerate(genes):
        y = pad_t + ri * cell_h
        if prev_cat is not None and cat != prev_cat:
            elems.append(f'<line x1="25" y1="{y}" x2="{w - pad_r}" y2="{y}" stroke="#111827" stroke-width="1.5"/>')
        prev_cat = cat

        cat_color = "#1d4ed8" if cat == "Intestinal" else ("#b45309" if cat == "Mesenchymal" else "#374151")
        elems.append(f'<text x="25" y="{y + 18}" font-size="10.5" font-weight="600" fill="{cat_color}">{cat}</text>')
        elems.append(f'<text x="{pad_l - 12}" y="{y + 18}" text-anchor="end" font-size="12" font-weight="700" fill="#111827">{gene}</text>')

        for ci, (ck, _) in enumerate(cols):
            x = pad_l + ci * cell_w
            ratio = expr[ck]["per_gene"].get(gene, {}).get("mean_hk_ratio", 0.0)
            lv = math.log2(ratio + 0.015)
            fill = color_ramp(lv)
            txt_color = "#ffffff" if (lv < -4.2 or lv > 0.6) else "#111827"
            elems.append(f'<rect x="{x}" y="{y}" width="{cell_w}" height="{cell_h}" fill="{fill}" stroke="#e5e7eb" stroke-width="0.8"/>')
            elems.append(f'<text x="{x + cell_w/2:.1f}" y="{y + 18}" text-anchor="middle" font-size="10.5" fill="{txt_color}">{ratio:.3f}</text>')

    # Footer summary ratios
    y_foot = pad_t + len(genes) * cell_h + 28
    elems.append(f'<text x="{pad_l - 12}" y="{y_foot}" text-anchor="end" font-size="11.5" font-weight="700" fill="#111827">Intest / Mesench:</text>')
    for ci, (ck, _) in enumerate(cols):
        cx = pad_l + ci * cell_w + cell_w / 2
        ir = expr[ck]["intestinal_mean_hk_ratio"]
        mr = expr[ck]["mesenchymal_mean_hk_ratio"]
        ratio_im = (ir / mr) if mr > 0 else 0.0
        elems.append(f'<text x="{cx:.1f}" y="{y_foot}" text-anchor="middle" font-size="11.5" font-weight="700" fill="#111827">{ratio_im:.2f}x</text>')

    elems.append("</svg>")
    svg_p = FIG_DIR / "fig2_intestinal_vs_mesenchymal_heatmap.svg"
    png_p = FIG_DIR / "fig2_intestinal_vs_mesenchymal_heatmap.png"
    svg_p.write_text("\n".join(elems), encoding="utf-8")
    svg_to_png(svg_p, png_p, w, h)
    return svg_p, png_p


def make_fig3_cohort(audit: dict[str, Any]) -> tuple[Path, Path]:
    """Fig 3: Cohort classification distribution across unseen 2024-2026 BioProjects."""
    w, h = 820, 440
    pad_l, pad_r, pad_t, pad_b = 75, 35, 75, 85
    plot_w = w - pad_l - pad_r
    plot_h = h - pad_t - pad_b

    dist = audit["pilot_summary"]["cohort_distribution"]
    total = max(1, audit["pilot_summary"]["cohort_2024_2026_runs"])
    cats = [
        ("A", "Tumor A", "#2563eb"),
        ("B", "Tumor B", "#0d9488"),
        ("C", "Tumor C", "#d97706"),
        ("Fourth", "Fourth Tumor", "#7c3aed"),
        ("Mixed/Contaminated", "Mixed", "#dc2626"),
        ("Unassigned", "Unassigned", "#6b7280"),
    ]
    max_cnt = max([dist.get(k, 0) for k, _, _ in cats] + [5])
    y_max = int(math.ceil((max_cnt + 2) / 5.0) * 5)

    elems: list[str] = [
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{w}" height="{h}" viewBox="0 0 {w} {h}" font-family="Helvetica Neue, Arial, sans-serif">',
        f'<rect x="0" y="0" width="{w}" height="{h}" fill="#ffffff"/>',
        f'<text x="{w/2:.1f}" y="30" text-anchor="middle" font-size="18" font-weight="700" fill="#111827">2024–2026 MC38 BioProject Classification (n = {total} Independent Studies)</text>',
        f'<text x="{w/2:.1f}" y="52" text-anchor="middle" font-size="12" fill="#4b5563">mc38-check k-mer audit on bounded 100k-read slices across stratified BioProjects</text>',
    ]

    for tick in range(0, y_max + 1, max(2, y_max // 5)):
        y = pad_t + plot_h * (1.0 - tick / y_max)
        elems.append(f'<line x1="{pad_l}" y1="{y:.1f}" x2="{w - pad_r}" y2="{y:.1f}" stroke="#e5e7eb" stroke-width="1"/>')
        elems.append(f'<text x="{pad_l - 10}" y="{y + 4:.1f}" text-anchor="end" font-size="11" fill="#374151">{tick}</text>')

    elems.append(f'<line x1="{pad_l}" y1="{pad_t}" x2="{pad_l}" y2="{pad_t + plot_h}" stroke="#374151" stroke-width="1.5"/>')
    elems.append(f'<line x1="{pad_l}" y1="{pad_t + plot_h}" x2="{w - pad_r}" y2="{pad_t + plot_h}" stroke="#374151" stroke-width="1.5"/>')
    elems.append(f'<text x="24" y="{pad_t + plot_h / 2}" text-anchor="middle" font-size="12" font-weight="600" fill="#111827" transform="rotate(-90 24 {pad_t + plot_h / 2})">BioProjects (1 run / BioProject)</text>')

    slot_w = plot_w / len(cats)
    bar_w = min(68, slot_w * 0.58)
    for idx, (k, lbl, col) in enumerate(cats):
        cnt = dist.get(k, 0)
        pct = 100.0 * cnt / total
        cx = pad_l + slot_w * (idx + 0.5)
        bh = plot_h * (cnt / y_max)
        bx = cx - bar_w / 2
        by = pad_t + plot_h - bh
        elems.append(f'<rect x="{bx:.1f}" y="{by:.1f}" width="{bar_w:.1f}" height="{bh:.1f}" fill="{col}" rx="4"/>')
        elems.append(f'<text x="{cx:.1f}" y="{by - 8:.1f}" text-anchor="middle" font-size="12" font-weight="700" fill="#111827">{cnt} ({fmt_pct_half_up(cnt, total)})</text>')
        elems.append(f'<text x="{cx:.1f}" y="{pad_t + plot_h + 22}" text-anchor="middle" font-size="12" font-weight="700" fill="#111827">{html.escape(lbl)}</text>')

    elems.append("</svg>")
    svg_p = FIG_DIR / "fig3_cohort_distribution.svg"
    png_p = FIG_DIR / "fig3_cohort_distribution.png"
    svg_p.write_text("\n".join(elems), encoding="utf-8")
    svg_to_png(svg_p, png_p, w, h)
    return svg_p, png_p


def main() -> int:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    audit = json.loads((DATA_DIR / "pilot_audit_results.json").read_text(encoding="utf-8"))
    f1 = make_fig1_spectra(audit)
    f2 = make_fig2_expression(audit)
    f3 = make_fig3_cohort(audit)
    print("Generated figures:", f1, f2, f3)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
