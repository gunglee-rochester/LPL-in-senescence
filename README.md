[README.md](https://github.com/user-attachments/files/35629830/README.md)
# P1 manuscript — custom analysis code

Custom Python code used to generate the lipidomics volcano plot (Fig. 4a), RNA-seq z-score heatmaps (Fig. 2e, 3a, 4d) and the liver aging-axis analyses (Fig. 6b–d).

GO enrichment (Fig. 2d; Azenta), image quantification (Fig. 1, ED Fig. 2; ImageJ), statistical tests on qPCR/TG/western blot data (GraphPad Prism) and spatial lipidomics were performed with standard or vendor software and are described in the Methods.

## 1. System requirements

**Operating system:** tested on Windows 11 Enterprise (version 25H2, OS build 26200). The code is pure Python and should run on any OS that supports Python ≥ 3.11.

**Software dependencies** (versions tested):

| Package | Version |
|---|---|
| Python | 3.13 |
| numpy | 2.5.3 |
| pandas | 3.0.5 |
| scipy | 1.18.1 |
| matplotlib | 3.11.2 |
| openpyxl | (any recent; for .xlsx I/O) |
| pydeseq2 | 0.6.0 |
| gseapy | 1.3.2 |

**Hardware:** no non-standard hardware is required; a standard desktop or laptop computer (≥ 8 GB RAM) is sufficient.

## 2. Installation guide

```bash
pip install numpy==2.5.3 pandas==3.0.5 scipy==1.18.1 matplotlib==3.11.2 \
            openpyxl pydeseq2==0.6.0 gseapy==1.3.2
```

Typical install time: ~5 min on a normal desktop computer.

## 3. Demo

The demo uses the data analysed in the manuscript (included in this folder):

| File | Used for |
|---|---|
| `Supplementary_Table_2_Lipidomics.xlsx` (sheet `1_Cells`) | Fig. 4a |
| `TPM_SenLL_SenLH_Prol_Sen.csv` (+ `genes_Fig3a.csv` for Fig. 3a) | Fig. 2e, 3a, 4d |
| `Liver_lipidomics_perMG_normalized_QC.xlsx` | Fig. 6c, 6d |
| `raw_counts_Liver.csv` | Fig. 6b (DESeq2 → GSEA) |
| `HALLMARK_INFLAMMATORY_RESPONSE.v2026.2.Hs.gmt` | Fig. 6b (MSigDB Hallmark) |

**Run:** place the files in the same folder as the script and run

```bash
python P1_analysis_code.py
```

**Expected output** (written to the working directory):

| Output | Figure |
|---|---|
| `Fig4a_volcano.svg`, `Fig4a_volcano_stats.csv` | Fig. 4a |
| `Fig2e_heatmap.svg`, `Fig2e_zscore.csv` | Fig. 2e |
| `Fig3a_heatmap.svg`, `Fig3a_zscore.csv` | Fig. 3a |
| `Fig4d_heatmap.svg`, `Fig4d_zscore.csv` | Fig. 4d |
| `Fig6_lipid_aging_stats.xlsx` (sheets `class_Aging`, `LPCsp_Aging`) | Fig. 6c, 6d |
| `Fig6c_lipid_class_forest.svg`, `Fig6d_LPC_species_waterfall.svg` | Fig. 6c, 6d |
| `DESeq2_liver_OldVeh_vs_Young.csv`, `liver_OldVeh_vs_Young.rnk` | Fig. 6b |
| `Fig6b_GSEA_HALLMARK_Inflammatory.svg` | Fig. 6b |

The console also prints the NES and nominal P value for HALLMARK_INFLAMMATORY_RESPONSE. Genes not found in a TPM table are reported as `[FigX] not found in TPM table: GENE`.

**Expected run time:** ~1 min on a normal desktop computer (most of the time is spent on DESeq2 and the 3,000-permutation GSEA).

## 4. Instructions for use

To run the code on your own data, edit the `CONFIG` block at the top of `P1_analysis_code.py`:

- **Lipidomics volcano:** set `CELL_LIPID_XLSX`, `CELL_LIPID_SHEET`, and the sample columns `PROL` and `SEN`. The table needs one row per lipid species, with `Species` and `Subclass` columns. Cut-offs are set by `VOLCANO_FC` and `VOLCANO_FDR`.
- **Heatmaps:** in `HEATMAPS`, give the TPM file (gene symbols in the first column, one column per sample), the gene list (a list, a dict of groups, or a CSV with `gene` and `category` columns) and the sample columns.
- **Liver aging axis:** set `LIVER_LIPID_XLSX`, `COUNTS_CSV`, `HALLMARK_GMT`, and the sample labels `YOUNG` and `OLD`. Cohort is assigned from the sample-name prefix (`P16`/`P21`).

## Reproduction instructions

Running `python P1_analysis_code.py` on the files above reproduces all quantitative results for Fig. 2e, 3a, 4a, 4d and 6b–d. Statistical models:

- **Fig. 4a:** technical replicates averaged per biological sample; species with a zero mean excluded; two-sided Student's t-test on log2 abundances with Benjamini–Hochberg FDR.
- **Heatmaps:** row-wise z-score of TPM (sample s.d.).
- **Fig. 6c, 6d:** OLS of log2(abundance per mg) ~ group + cohort.
- **Fig. 6b:** DESeq2 (~ cohort + group), Wald statistic used as the ranking metric, then preranked GSEA (3,000 permutations, seed 7).

## License

MIT License (see `LICENSE`).
