# NFILZ (19p13.2) as a Candidate Innate Lymphoid Cell Transcriptional Regulator Linking Severe Extra-Uterine Endometriosis, Atopic Dermatitis, and a Single-Protein CSF2 Target-Engagement Readout

![Figure 1](figures/figure1_nfilz_endo_ad.png)

## Summary

Human genetic, plasma proteomic, and single-cell analyses nominate **`NFILZ`** (`A0A5F9ZHS7`, formerly annotated as `LINC01862`), a virtually uncharacterized `NFIL3`-like basic leucine zipper (bZIP) transcription factor at `19p13.2`, as a candidate regulator of severe extra-uterine endometriosis shared with atopic dermatitis (`H4 = 0.980`). Across UK Biobank Pharma Proteomics Project (UKB-PPP, 2,953 Olink proteins), Sun 2018, and published SomaScan/deCODE pQTL studies, the `19p13.2` endometriosis risk haplotype (`rs4499342`, `19_8677078_C_T`, `p.R105W`; FinnGen tag `rs2967684`, `19_8676789_G_A`) perturbs exactly one circulating protein in trans: **`CSF2` (GM-CSF)** (`beta = -0.202 SD`, `p = 1.35e-13`, `PIP = 0.943`, `H4 = 0.979` with ASRM Stage III/IV endometriosis). Crucially, however, 12 independent `cis-CSF2` pQTLs at `5q31.1` (`p = 1e-149` to `1e-7`) and `cis-CSF2RB` (`p = 1e-323`) are uniformly null on endometriosis (`P = 0.34` to `0.96`). This separation shows that circulating `CSF2` is a razor-sharp **target-engagement readout** of `NFILZ` activity in innate lymphoid cells (ILCs) rather than a systemic GM-CSF causal mediator, redirecting wet-lab follow-up toward mapping the broader `NFILZ` ILC/type-2 regulon.

## Non-Overlapping Genetics and Extra-Uterine Specificity

Because FinnGen R12 is included inside the full `Koller et al. 2026` European meta-analysis (`Koller_EUR`, `rs4499342` `Z = +6.44`, `P = 1.18e-10`), replication is evaluated strictly between non-overlapping cohorts: **`Koller_wo_Adeno`** (UK Biobank + All of Us only, zero FinnGen overlap) versus **`FinnGen R12`**.

- **Strictly non-overlapping replication:** Risk allele `T` at `rs4499342` (`19_8677078_C_T`) replicates concordantly in `Koller_wo_Adeno` (`Z = +3.75`, `P = 1.75e-4`) and `FinnGen R12` (`rs2967684`, `Z = +5.36`, `P = 8.50e-8`).
- **Extra-uterine severity gradient:** In FinnGen R12 subtypes, the signal concentrates in **ASRM Stage III/IV** (`P = 1.27e-13`), **ovarian endometrioma** (`P = 3.94e-10`), and **pelvic peritoneum** (`P = 2.55e-6`).
- **Negative controls:** The locus is null in uterine-confined adenomyosis (`Koller_Adeno P = 0.57`; `FinnGen_Adeno P = 0.28`), uterine fibroids (`P = 0.056`), PCOS (`P = 0.19`), menorrhagia (`P = 0.052`), and anthropometric traits (BMI, WHR, height).
- **Phenome-wide twins (immune and reproductive):** The same risk haplotype formally colocalizes with primary **atopic dermatitis** (`19_8679457_C_T`, `P = 1e-49`, `r^2 = 0.957`, **`H4 = 0.980`**), eczema (`H4 = 0.981`), **offspring birth weight** (`z = -10.4`, `P = 2e-25`, **`H4 = 0.981`**), basophil count/fraction (`H4 = 0.981` / `0.975`, `P = 1e-18`), eosinophil count (`H4 = 0.980`), and autoimmune hypothyroidism (`H4 = 0.971`).

## Locus Attribution and Proteome Specificity

Every OpenTargets 26.09 endometriosis credible set at `19p13.2` (overall, clinical, Stage III/IV, ovary, deep, rectovaginal) assigns **`NFILZ`** as the sole prioritized gene (`L2G = 0.614-0.656`, no competing gene above `0.05`). Neighboring genes in `chr19:8.4-9.3 Mb` (`MYO1F`, `ADAMTS10`, `ACTL9`, `MUC16`/CA-125, `OLFM2`, `COL5A3`, `RDH8`) carry zero eQTLs, sQTLs, or pQTLs in LD (`r^2 >= 0.2`) with `rs4499342` and zero colocalisations with endometriosis (`ACTL9` drives a separate secondary atopic dermatitis signal at `8.703-8.708 Mb`, and `MUC16` sits 172-333 kb downstream with `r^2 = 0`).

Across all Olink (`UKB-PPP`) and SomaScan pQTL panels, `CSF2` is the **only** trans-pQTL hit by `rs4499342` (`beta = -0.202 SD`, `p = 1.35e-13`, `H4 = 0.979` Stage III/IV, `0.977` Ovary and Deep). Yet two-sample Mendelian randomization across `cis-CSF2` pQTLs (`5q31.1`: 12 UKB-PPP instruments total, 9 matched in `Koller_EUR`, 3 matched in `FinnGen R12`, with or without missense `rs25882` `I117T`) is null across `Koller_EUR` (`IVW Z = -0.95`, `P = 0.344`), `Koller_wo_Adeno` (`Z = -0.38`, `P = 0.706`), `FinnGen R12` overall (`IVW = +0.03 +/- 0.08` per SD CSF2, `P = 0.714`, which is `4.9 SE` away from the `-0.35` effect expected under full mediation), `FG_Ovary` (`P = 0.964`), and `FG_Stage3/4` (`P = 0.478`, `6.8 SE` away from `-0.62`), as is `cis-CSF2RB` (`rs2239749`, `P = 0.902`). Systemic plasma GM-CSF is therefore cleanly ruled out as the causal mediator.

## Cell-Type Convergence, Structure, and Caveats

- **Shared cellular niche:** In Human Protein Atlas single-cell data, `NFILZ` (`7.7 nCPM`) and `CSF2` (`59.2 nCPM`) share the exact #1 somatic cell type in the human body: **innate lymphoid cells (ILCs)**, with secondary enrichment in basophils/mast cells. In paired eutopic/ectopic endometriosis scRNA-seq (`GSE247695`), `LINC01862` (`NFILZ`) is upregulated in ectopic peritoneal macrophages (`log2FC = +1.21`), while `CSF2` maps to lesion mast cells (`spec = +2.74`).
- **Structural context (`AF-A0A5F9ZHS7-F1-model_v6`):** `NFILZ` contains a high-confidence cationic bZIP helix (`residues 42-98`, `pLDDT = 96.2`, global net charge `+14.5`). `p.R105W` (`pLDDT = 50.7`, `AlphaMissense = 0.125`, likely benign) sits just C-terminal to the bZIP helix (`P104-R105-A106-L107`), pointing to cis-regulatory dosage or C-flank cofactor/dimerization modulation rather than core DNA-contact disruption.
- **Caveats:** (1) **Blood cell-composition confounding:** Because the `19p13.2` haplotype strongly colocalizes with basophil fraction (`H4 = 0.975`) and eosinophil count (`H4 = 0.980`), the plasma `CSF2` trans-pQTL could reflect altered blood basophil/eosinophil abundance rather than intracellular `NFILZ` transcriptional activity in ILCs; conditioning the UKB-PPP `CSF2` pQTL on basophil and eosinophil counts is a direct computational test. (2) **Unreviewed ORF and distal `ZNF561`:** `NFILZ` (`A0A5F9ZHS7`) is an unreviewed TrEMBL ORF at a former lncRNA locus (`LINC01862`) and `p.R105W` is predicted benign (`AlphaMissense = 0.125`), so protein-level translation (Ribo-seq/MS) requires confirmation; a distal gene ~915 kb downstream, **`ZNF561`** (`chr19:9.59-9.62 Mb`), also shows weak long-range colocalising eQTL/sQTL signals (`CD4+ T-cell eQTL P = 1e-5, H4 = 0.949`; `adrenal sQTL P = 1e-6, H4 = 0.978`) and should be included as a CRISPRi specificity control. (3) **Maternal/reproductive pleiotropy:** Strong colocalisation with offspring birth weight (`H4 = 0.981`) suggests broader maternal/reproductive-tract biology beyond ILCs alone. (4) East Asian replication in `Koller_EAS` is directionally concordant (`Z = +0.82`) but underpowered.

## Proposed 2-Week Wet-Lab Test

Perturb `NFILZ` (`LINC01862`) by CRISPRi knockdown and CRISPRa/overexpression in human primary ILC2/ILC3 (or `PMA/ionomycin`-stimulated human mast/NK lines that co-express `NFILZ` and `CSF2`), using **secreted `CSF2` (GM-CSF) ELISA as the positive-control target-engagement readout**. Profile the full `NFILZ` regulon by RNA-seq and CUT&RUN/ChIP-seq to identify the downstream type-2/tissue-remodeling effectors driving both atopic dermatitis and severe extra-uterine endometriosis. Include a `ZNF561` CRISPRi arm as a specificity control.

## Reproducing the Analysis and Figure 1

All derived tables in `data/` and `figures/figure1_nfilz_endo_ad.png` regenerate locally with `uv`:

```bash
uv run python scripts/reproduce_all.py
```

Data sources: Koller et al. 2026 (*Nature Genetics*, `PMID:42056605`), FinnGen R12, OpenTargets Genetics 26.09 (UKB-PPP EUR Olink, Sun 2018, GTEx v10), AlphaFold DB v6, Human Protein Atlas, and GEO `GSE247695` / `GSE303635`. MIT License.
