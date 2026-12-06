"""Generate Figure 1 (300 DPI, 3-panel Okabe-Ito) for the NFILZ (19p13.2) release."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIG_OUT = ROOT / "figures" / "figure1_nfilz_endo_ad.png"

# Okabe-Ito colorblind-safe palette
C_BLUE = "#0072B2"
C_VERMILION = "#D55E00"
C_TEAL = "#009E73"
C_ORANGE = "#E69F00"
C_PURPLE = "#CC79A7"
C_SKY = "#56B4E9"
C_GREY = "#7F7F7F"
C_DARK = "#222222"


def main() -> None:
    gen = pd.read_csv(DATA / "nfilz_endo_genetics.csv")
    mr = pd.read_csv(DATA / "nfilz_csf2_mr_audit.csv")
    exp = pd.read_csv(DATA / "nfilz_expression_summary.csv")

    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 8.5,
        "axes.titlesize": 9.8,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.5,
        "xtick.labelsize": 7.8,
        "ytick.labelsize": 7.8,
        "axes.spines.top": False,
        "axes.spines.right": False,
    })

    fig = plt.figure(figsize=(15.2, 5.8), dpi=300, facecolor="white")
    gs = fig.add_gridspec(2, 3, width_ratios=[1.22, 1.05, 1.08], height_ratios=[1.25, 0.85],
                          wspace=0.34, hspace=0.42, left=0.145, right=0.985, top=0.88, bottom=0.11)

    # ------------------------------------------------------------------
    # PANEL A: Forest / Signed Z-score across non-overlapping Endo, Subtypes,
    #          Negative Controls & Atopic Dermatitis / Basophil Twins
    # ------------------------------------------------------------------
    ax_a = fig.add_subplot(gs[:, 0])

    # Curate ordered rows from nfilz_endo_genetics.csv (strictly non-overlapping!)
    def get_row(rsid, cohort, trait_sub):
        sub = gen[(gen["rsid"] == rsid) & (gen["cohort"] == cohort) & (gen["trait"].str.contains(trait_sub, regex=False))]
        return sub.iloc[0]

    panel_a_items = [
        ("UKB+AoU Endo (wo_Adeno)\n[non-overlap, rs4499342]", get_row("rs4499342", "Koller_wo_Adeno", "excl. adenomyosis"), C_BLUE),
        ("FinnGen R12 Endo (All)\n[non-overlap, rs2967684]", get_row("rs2967684", "FinnGen_R12", "All, N14"), C_BLUE),
        ("FG ASRM Stage III/IV", get_row("rs2967684", "FinnGen_R12", "ASRM Stage III/IV"), C_VERMILION),
        ("FG Ovarian Endometrioma", get_row("rs2967684", "FinnGen_R12", "Endometrioma"), C_VERMILION),
        ("FG Pelvic Peritoneum", get_row("rs2967684", "FinnGen_R12", "pelvic peritoneum"), C_VERMILION),
        ("FG Deep Infiltrating", get_row("rs2967684", "FinnGen_R12", "Deep infiltrating"), C_VERMILION),
        ("Koller Adenomyosis (EUR)", get_row("rs4499342", "Koller_Adeno", "Adenomyosis"), C_GREY),
        ("FG Adenomyosis (Uterus)", get_row("rs2967684", "FinnGen_R12", "N14_ENDOMETRIOSIS_UTERUS"), C_GREY),
        ("FG Uterine Fibroids", get_row("rs2967684", "FinnGen_R12", "Uterine fibroids"), C_GREY),
        ("FG PCOS", get_row("rs2967684", "FinnGen_R12", "PCOS"), C_GREY),
        ("FG Menorrhagia", get_row("rs2967684", "FinnGen_R12", "Menorrhagia"), C_GREY),
        ("Atopic Dermatitis (H4=0.980)", get_row("rs4499342", "OT26.09_GCST", "Atopic dermatitis"), C_TEAL),
        ("Basophil Fraction (H4=0.975)", get_row("rs4499342", "OT26.09_GCST", "Basophil"), C_TEAL),
    ]

    y_pos = np.arange(len(panel_a_items))[::-1]
    ax_a.axvline(0, color="#444444", lw=0.9, ls="--", zorder=1)
    ax_a.axvspan(-1.96, 1.96, color="#F2F2F2", zorder=0)

    # Category divider lines
    ax_a.axhline(6.5, color="#CCCCCC", lw=0.7, ls=":")
    ax_a.axhline(1.5, color="#CCCCCC", lw=0.7, ls=":")

    for idx, (label, row, col) in enumerate(panel_a_items):
        y = y_pos[idx]
        z = float(row["z"])
        p = float(row["p"])
        ax_a.hlines(y, z - 1.96, z + 1.96, color=col, lw=2.0, alpha=0.85, zorder=2)
        ax_a.scatter([z], [y], color=col, s=46, zorder=3, edgecolors="white", linewidths=0.6)
        p_txt = f"P={p:.1e}" if p < 1e-3 else f"P={p:.2f}"
        if z >= 0:
            ax_a.text(z + 2.25, y, p_txt, va="center", ha="left", fontsize=7.1, color=C_DARK)
        else:
            ax_a.text(z - 2.25, y, p_txt, va="center", ha="right", fontsize=7.1, color=C_DARK)

    ax_a.set_yticks(y_pos)
    ax_a.set_yticklabels([x[0] for x in panel_a_items], fontsize=7.6)
    ax_a.set_xlim(-16.8, 17.2)
    ax_a.set_xlabel("Signed GWAS Z-score (95% CI; ALT risk allele)")
    ax_a.set_title("A. Non-Overlapping Replication, Specificity & Twins", loc="left", pad=8)

    # Legend / group annotations on Panel A
    ax_a.text(-16.2, 12.25, "Extra-uterine Endo", fontsize=7.1, color=C_VERMILION, fontweight="bold")
    ax_a.text(-16.2, 5.85, "Negative Controls\n(null)", fontsize=7.0, color=C_GREY, fontweight="bold")
    ax_a.text(-16.2, 0.75, "Type-2 / ILC Twins", fontsize=7.0, color=C_TEAL, fontweight="bold")

    # ------------------------------------------------------------------
    # PANEL B: Target-Engagement Biomarker (trans NFILZ->CSF2) vs
    #          Dead-Null 12-SNP cis-CSF2 MR (5q31.1) & cis-CSF2RB
    # ------------------------------------------------------------------
    ax_b = fig.add_subplot(gs[:, 1])

    cis_csf2 = mr[(mr["instrument_class"] == "cis_CSF2") & mr["k_eur_z"].notna()]
    cis_rb = mr[(mr["instrument_class"] == "cis_CSF2RB") & mr["k_eur_z"].notna()]
    trans_row = mr[mr["instrument_class"] == "trans_NFILZ_to_CSF2"].iloc[0]

    ax_b.axhline(0, color="#666666", lw=0.8, ls="--", zorder=1)
    ax_b.axvline(0, color="#666666", lw=0.8, ls="--", zorder=1)

    # Plot cis-CSF2 IVs
    ax_b.scatter(cis_csf2["pqtl_beta"], cis_csf2["k_eur_z"], color=C_BLUE, s=48,
                 alpha=0.88, edgecolors="white", linewidths=0.6, label="cis-CSF2 pQTLs (5q31.1, k=9)", zorder=3)
    # Highlight I117T rs25882
    i117t = cis_csf2[cis_csf2["rsid"] == "rs25882"].iloc[0]
    ax_b.annotate("rs25882 (I117T)\nP=7.4e-149", xy=(i117t["pqtl_beta"], i117t["k_eur_z"]),
                  xytext=(0.055, -2.55), fontsize=7.0, color=C_BLUE,
                  arrowprops=dict(arrowstyle="->", color=C_BLUE, lw=0.8))

    # Plot cis-CSF2RB IVs (capped x for display or plotted honestly with note)
    cis_rb_in = cis_rb[cis_rb["pqtl_beta"].abs() <= 0.30]
    ax_b.scatter(cis_rb_in["pqtl_beta"], cis_rb_in["k_eur_z"], color=C_GREY, marker="s", s=34,
                 alpha=0.75, edgecolors="white", linewidths=0.5, label="cis-CSF2RB pQTLs (22q12.3)", zorder=2)

    # Fit flat IVW line for cis-CSF2
    bx = cis_csf2["pqtl_beta"].to_numpy()
    zy = cis_csf2["k_eur_z"].to_numpy()
    slope = float(np.sum(bx * zy) / np.sum(bx * bx))
    xs = np.linspace(-0.26, 0.18, 100)
    ax_b.plot(xs, slope * xs, color=C_BLUE, lw=1.6, ls="-", alpha=0.85,
              label="cis-CSF2 IVW (P=0.34; FG St3/4 P=0.48)", zorder=2)

    # Plot trans NFILZ -> CSF2 outlier
    ax_b.scatter([trans_row["pqtl_beta"]], [trans_row["k_eur_z"]], color=C_VERMILION, marker="*",
                 s=190, edgecolors=C_DARK, linewidths=0.7, label="trans NFILZ p.R105W -> CSF2", zorder=5)
    ax_b.annotate("NFILZ p.R105W (rs4499342)\nCSF2 beta = -0.202 SD (1.35e-13)\nSole trans-pQTL (H4 = 0.979)",
                  xy=(trans_row["pqtl_beta"], trans_row["k_eur_z"]),
                  xytext=(-0.255, 3.65), fontsize=7.3, fontweight="bold", color=C_VERMILION,
                  bbox=dict(boxstyle="round,pad=0.3", fc="#FFF5F0", ec=C_VERMILION, lw=0.8),
                  arrowprops=dict(arrowstyle="->", color=C_VERMILION, lw=1.1))

    # Add summary box for null cis-MR across all cohorts
    null_box = (
        "Systemic GM-CSF MR is NULL:\n"
        "  cis-CSF2 (K_EUR): P = 0.344\n"
        "  cis-CSF2 (UKB+AoU): P = 0.706\n"
        "  cis-CSF2 (FG St3/4): P = 0.478\n"
        "  cis-CSF2 (FG Ovary): P = 0.964\n"
        "  cis-CSF2RB (rs2239749): P = 0.902"
    )
    ax_b.text(-0.255, -3.55, null_box, fontsize=6.9, color=C_DARK, va="bottom", ha="left",
              bbox=dict(boxstyle="round,pad=0.32", fc="#F7F9FB", ec="#B0C4DE", lw=0.8))

    ax_b.set_xlim(-0.275, 0.21)
    ax_b.set_ylim(-3.8, 7.6)
    ax_b.set_xlabel("Plasma CSF2 / CSF2RB pQTL effect (SD per ALT)")
    ax_b.set_ylabel("Endometriosis GWAS Z-score (Koller EUR)")
    ax_b.set_title("B. CSF2 Is a Target-Engagement Readout, Not Causal", loc="left", pad=8)
    ax_b.legend(loc="upper right", fontsize=6.8, frameon=True, facecolor="white", framealpha=0.9)

    # ------------------------------------------------------------------
    # PANEL C (Top): HPA Single-Cell Co-Enrichment of NFILZ & CSF2
    # ------------------------------------------------------------------
    ax_c1 = fig.add_subplot(gs[0, 2])
    hpa = exp[exp["source"] == "HPA_single_cell"]
    cts = [
        ("innate lymphoid cells", "ILCs"),
        ("t-cells", "T-cells"),
        ("mast cells", "Mast\ncells"),
        ("pericytes", "Pericytes"),
        ("macrophages", "Macro-\nphages"),
        ("endometrial stromal cells", "Endom.\nstroma"),
    ]
    nfilz_vals = []
    csf2_vals = []
    for raw_ct, _ in cts:
        nv = hpa[(hpa["gene"] == "NFILZ") & (hpa["context"] == raw_ct)]["value"]
        cv = hpa[(hpa["gene"] == "CSF2") & (hpa["context"] == raw_ct)]["value"]
        nfilz_vals.append(float(nv.iloc[0]) if len(nv) else 0.0)
        csf2_vals.append(float(cv.iloc[0]) if len(cv) else 0.0)

    x = np.arange(len(cts))
    w = 0.36
    # Use log1p(nCPM) so both NFILZ (7.7) and CSF2 (59.2) are crisp on one axis
    b1 = ax_c1.bar(x - w / 2, np.log1p(nfilz_vals), width=w, color=C_VERMILION, label="NFILZ (nCPM)", edgecolor="white", lw=0.5)
    b2 = ax_c1.bar(x + w / 2, np.log1p(csf2_vals), width=w, color=C_TEAL, label="CSF2 (nCPM)", edgecolor="white", lw=0.5)

    for rect, raw_v in zip(b1, nfilz_vals):
        if raw_v >= 0.5:
            ax_c1.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 0.08,
                       f"{raw_v:.1f}", ha="center", va="bottom", fontsize=6.6, color=C_VERMILION, fontweight="bold")
    for rect, raw_v in zip(b2, csf2_vals):
        if raw_v >= 0.5:
            ax_c1.text(rect.get_x() + rect.get_width() / 2, rect.get_height() + 0.08,
                       f"{raw_v:.1f}", ha="center", va="bottom", fontsize=6.6, color=C_TEAL, fontweight="bold")

    ax_c1.set_xticks(x)
    ax_c1.set_xticklabels([c[1] for c in cts], fontsize=7.3)
    ax_c1.set_ylabel("log(1 + nCPM)")
    ax_c1.set_ylim(0, 4.95)
    ax_c1.set_title("C. HPA ILC Co-Enrichment & 2-Week Assay", loc="left", pad=8)
    ax_c1.legend(loc="upper right", fontsize=7.0, frameon=False)

    # ------------------------------------------------------------------
    # PANEL C (Bottom): NFILZ Domain Schematic + 2-Week ILC Regulon Screen
    # ------------------------------------------------------------------
    ax_c2 = fig.add_subplot(gs[1, 2])
    ax_c2.set_xlim(0, 10)
    ax_c2.set_ylim(0, 4.5)
    ax_c2.axis("off")

    # Protein bar: NFILZ (A0A5F9ZHS7, 250 aa)
    ax_c2.text(0.1, 4.15, "NFILZ (UniProt A0A5F9ZHS7, 250 aa; 19p13.2)", fontsize=7.5, fontweight="bold", color=C_DARK)
    # Backbone
    ax_c2.add_patch(FancyBboxPatch((0.2, 3.15), 9.4, 0.52, boxstyle="round,pad=0.04", fc="#EAEAEA", ec="#888888", lw=0.8))
    # bZIP domain 42-98 (scaled 0..250 -> 0.2..9.6)
    x_bzip = 0.2 + (42 / 250) * 9.4
    w_bzip = ((98 - 42) / 250) * 9.4
    ax_c2.add_patch(FancyBboxPatch((x_bzip, 3.10), w_bzip, 0.62, boxstyle="round,pad=0.04", fc=C_BLUE, ec=C_DARK, lw=0.8))
    ax_c2.text(x_bzip + w_bzip / 2, 3.41, "bZIP (42-98)", ha="center", va="center", fontsize=6.9, color="white", fontweight="bold")
    # R105W pin
    x_r105 = 0.2 + (105 / 250) * 9.4
    ax_c2.plot([x_r105, x_r105], [3.72, 4.02], color=C_VERMILION, lw=1.4)
    ax_c2.scatter([x_r105], [3.72], color=C_VERMILION, s=28, zorder=5)
    ax_c2.text(x_r105 + 0.15, 3.88, "R105W (rs4499342, AM=0.125)", fontsize=6.8, color=C_VERMILION, fontweight="bold", va="center")

    # 2-week ILC regulon screen box
    assay_txt = (
        "Proposed 2-Week Wet-Lab Test (Human ILC2 / Mast Cells):\n"
        "1. CRISPRi/a of NFILZ (19p13.2) + WT vs R105W rescue\n"
        "2. Positive-control readout: secreted CSF2 (GM-CSF) ELISA\n"
        "3. Discovery readout: RNA-seq + NFILZ CUT&RUN to map the\n"
        "   causal type-2 / peritoneal-clearance regulon"
    )
    ax_c2.add_patch(FancyBboxPatch((0.15, 0.12), 9.65, 2.58, boxstyle="round,pad=0.12", fc="#F5FAF8", ec=C_TEAL, lw=0.9))
    ax_c2.text(0.42, 2.48, assay_txt, fontsize=6.95, color=C_DARK, va="top", ha="left", linespacing=1.35)

    fig.suptitle("NFILZ (19p13.2): Orphan bZIP Factor Linking Severe Extra-Uterine Endometriosis, Atopic Dermatitis & ILC CSF2",
                 fontsize=11.4, fontweight="bold", y=0.965, color=C_DARK)

    FIG_OUT.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_OUT, dpi=300)
    plt.close(fig)
    print(f"Saved Figure 1 -> {FIG_OUT}")


if __name__ == "__main__":
    main()
