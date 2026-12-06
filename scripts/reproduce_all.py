"""Reproduce all key statistics for the NFILZ (19p13.2) -> CSF2 / Endometriosis release.

Runs strictly on the self-contained derived CSVs in data/ with zero external paths.
"""

from pathlib import Path
import math
import numpy as np
import pandas as pd
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def ivw_z_from_z(pqtl_beta: np.ndarray, outcome_z: np.ndarray) -> tuple[float, float, int]:
    """Sample-size-weighted directional IVW Z using pQTL beta as instrument weight."""
    mask = np.isfinite(pqtl_beta) & np.isfinite(outcome_z)
    b = pqtl_beta[mask]
    z = outcome_z[mask]
    k = len(b)
    if k == 0:
        return float("nan"), float("nan"), 0
    num = float(np.sum(b * z))
    den = float(np.sqrt(np.sum(b * b)))
    ivw_z = num / den
    ivw_p = float(2.0 * norm.sf(abs(ivw_z)))
    return ivw_z, ivw_p, k


def ivw_beta_se(pqtl_beta: np.ndarray, out_beta: np.ndarray, out_se: np.ndarray) -> tuple[float, float, float, float, int]:
    """Fixed-effect inverse-variance weighted (IVW) MR beta, SE, Z, P."""
    mask = np.isfinite(pqtl_beta) & np.isfinite(out_beta) & np.isfinite(out_se) & (out_se > 0)
    bx = pqtl_beta[mask]
    by = out_beta[mask]
    sy = out_se[mask]
    k = len(bx)
    if k == 0:
        return float("nan"), float("nan"), float("nan"), float("nan"), 0
    w = (bx / sy) ** 2
    beta_ivw = float(np.sum((bx * by) / (sy ** 2)) / np.sum(w))
    se_ivw = float(1.0 / np.sqrt(np.sum(w)))
    z_ivw = beta_ivw / se_ivw
    p_ivw = float(2.0 * norm.sf(abs(z_ivw)))
    return beta_ivw, se_ivw, z_ivw, p_ivw, k


def main() -> None:
    gen = pd.read_csv(DATA / "nfilz_endo_genetics.csv")
    mr = pd.read_csv(DATA / "nfilz_csf2_mr_audit.csv")
    exp = pd.read_csv(DATA / "nfilz_expression_summary.csv")

    print("=" * 78)
    print("1. NFILZ (19p13.2) STRICTLY NON-OVERLAPPING REPLICATION & SUBTYPE SPECIFICITY")
    print("=" * 78)
    for _, r in gen.iterrows():
        h4_str = f" | H4={r['coloc_h4_with_endo']:.3f}" if pd.notna(r["coloc_h4_with_endo"]) else ""
        z_str = f"{r['z']:+6.2f}" if pd.notna(r["z"]) else "   NA "
        print(f"  [{r['category']:16s}] {r['rsid']:10s} | {r['cohort']:16s} | {r['trait'][:42]:42s} | Z={z_str} P={r['p']:.2e}{h4_str}")

    # Strictly non-overlapping Stouffer combination: Koller_wo_Adeno (UKB+AoU) + FinnGen_R12 (All)
    wa_row = gen[(gen["rsid"] == "rs2967684") & (gen["cohort"] == "Koller_wo_Adeno")].iloc[0]
    fg_row = gen[(gen["rsid"] == "rs2967684") & (gen["trait"].str.contains("All, N14_ENDOMETRIOSIS"))].iloc[0]
    stouffer_z = (wa_row["z"] + fg_row["z"]) / math.sqrt(2.0)
    stouffer_p = float(2.0 * norm.sf(abs(stouffer_z)))
    print(f"\n  Non-overlapping replication (rs2967684): UKB+AoU Z={wa_row['z']:+.2f} (P={wa_row['p']:.2e}) "
          f"+ FinnGen R12 Z={fg_row['z']:+.2f} (P={fg_row['p']:.2e}) -> Stouffer Z={stouffer_z:+.2f} (P={stouffer_p:.2e})")

    assert wa_row["z"] > 3.5 and fg_row["z"] > 5.0 and wa_row["z"] * fg_row["z"] > 0
    adeno_k = gen[(gen["rsid"] == "rs4499342") & (gen["cohort"] == "Koller_Adeno")].iloc[0]
    adeno_fg = gen[(gen["rsid"] == "rs2967684") & (gen["trait"].str.contains("Adenomyosis"))].iloc[0]
    assert adeno_k["p"] > 0.5 and adeno_fg["p"] > 0.2, "Adenomyosis negative control failed!"

    print("\n" + "=" * 78)
    print("2. TARGET-ENGAGEMENT BIOMARKER (trans NFILZ->CSF2) VS SYSTEMIC CAUSAL MR (cis-CSF2)")
    print("=" * 78)
    tr = mr[mr["instrument_class"] == "trans_NFILZ_to_CSF2"].iloc[0]
    print(f"  trans-pQTL NFILZ->CSF2: {tr['rsid']} ({tr['variant_id']}) | beta={tr['pqtl_beta']:+.4f} SD | P={tr['pqtl_p']:.2e} | PIP={tr['pqtl_pip']:.3f}")
    assert tr["pqtl_beta"] < -0.19 and tr["pqtl_p"] < 1e-12

    cis_all = mr[mr["instrument_class"] == "cis_CSF2"]
    cis_no_miss = cis_all[cis_all["rsid"] != "rs25882"]
    cis_rb = mr[mr["instrument_class"] == "cis_CSF2RB"]

    for label, sub in [
        ("cis-CSF2 (all 12 CS)", cis_all),
        ("cis-CSF2 (excl. rs25882 I117T)", cis_no_miss),
        ("cis-CSF2RB (22q12.3)", cis_rb),
    ]:
        zk, pk, kk = ivw_z_from_z(sub["pqtl_beta"].to_numpy(), sub["k_eur_z"].to_numpy())
        zw, pw, kw = ivw_z_from_z(sub["pqtl_beta"].to_numpy(), sub["k_woadeno_z"].to_numpy())
        ba, sea, za, pa, ka = ivw_beta_se(sub["pqtl_beta"].to_numpy(), sub["fg_all_beta"].to_numpy(), sub["fg_all_se"].to_numpy())
        bs, ses, zs, ps, ks = ivw_beta_se(sub["pqtl_beta"].to_numpy(), sub["fg_st34_beta"].to_numpy(), sub["fg_st34_se"].to_numpy())
        bo, seo, zo, po, ko = ivw_beta_se(sub["pqtl_beta"].to_numpy(), sub["fg_ovary_beta"].to_numpy(), sub["fg_ovary_se"].to_numpy())
        print(f"  {label:32s} | K_EUR Z={zk:+.2f} (P={pk:.3f}, k={kk}) | woAd Z={zw:+.2f} (P={pw:.3f}, k={kw}) "
              f"| FG_All Z={za:+.2f} (P={pa:.3f}, k={ka}) | FG_St34 Z={zs:+.2f} (P={ps:.3f}, k={ks}) | FG_Ovary Z={zo:+.2f} (P={po:.3f}, k={ko})")
        assert pk > 0.2 and pw > 0.2, f"Unexpected cis-MR signal for {label}"

    print("\n" + "=" * 78)
    print("3. HPA SINGLE-CELL CO-ENRICHMENT (NFILZ & CSF2) + GSE247695 SUMMARY")
    print("=" * 78)
    hpa = exp[exp["source"] == "HPA_single_cell"]
    for g in ["NFILZ", "CSF2"]:
        top = hpa[(hpa["gene"] == g) & (hpa["context"] != "late spermatids")].sort_values("value", ascending=False).head(5)
        top_str = ", ".join([f"{r['context']} ({r['value']:.1f})" for _, r in top.iterrows()])
        print(f"  HPA top somatic cells for {g:5s}: {top_str}")

    ilc_nfilz = hpa[(hpa["gene"] == "NFILZ") & (hpa["context"] == "innate lymphoid cells")]["value"].iloc[0]
    ilc_csf2 = hpa[(hpa["gene"] == "CSF2") & (hpa["context"] == "innate lymphoid cells")]["value"].iloc[0]
    assert ilc_nfilz > 5.0 and ilc_csf2 > 50.0, "Expected ILC co-enrichment for NFILZ and CSF2"

    print("\nALL CHECKS PASSED (exit 0).")


if __name__ == "__main__":
    main()
