# Maize-GWAS-ML-Genomic-Prediction
Reproducible, leakage-free multi-trait GWAS (GLM, PCA, MLM Q+K) and genomic prediction pipeline (Ridge, RF, XGBoost, PyTorch 1D-CNN) with SHAP explainability and Ensembl Plants gene lookup in Maize.
# Multi-Trait Maize GWAS & Genomic Prediction Pipeline

An end-to-end, reproducible, and leakage-free **Genome-Wide Association Study (GWAS)** and **genomic prediction** workflow analyzing **flowering time (`dpoll`)** and **ear height (`EarHT`)** in the public **Maize Diversity Panel** (*Zea mays*).

**Author:** Sakshi Dhiman (M.Sc. Biotechnology)  
**Tools:** Python, NumPy, Pandas, SciPy, Scikit-learn, XGBoost, PyTorch, SHAP, Matplotlib, Ensembl Plants REST API

---

## Project Overview

This repository compares classical statistical genetics models with machine learning and deep learning models across two agronomically important quantitative traits:

1. **Flowering Time (`dpoll`)** — days to pollen shed (higher heritability)
2. **Ear Height (`EarHT`)** — height of the ear node (moderate heritability)

The pipeline enforces **strict in-fold preprocessing** (median imputation, scaling, PCA, and feature selection inside each cross-validation fold) to prevent data leakage.

---

## Methodology

1. **Data Alignment & QC:** Aligned phenotype and genotype IDs from public Maize Diversity Panel files (`mdp_traits.txt`, `mdp_numeric.txt`, `mdp_SNP_information.txt`). Filtered SNPs by missingness (>5%) and minor allele frequency (MAF < 0.05 / monomorphic).
2. **Population Structure & Kinship:** Computed Principal Component Analysis (PCA, $Q$) and the VanRaden Genomic Relationship/Kinship Matrix ($K$).
3. **Statistical GWAS:** Benchmarked three association models using genomic inflation factor ($\lambda_{GC}$) and QQ/Manhattan plots:
   - Naive GLM
   - GLM + PCA ($Q$)
   - Mixed Linear Model (MLM, $Q+K$)
4. **5-Fold Cross-Validation Genomic Prediction:** Evaluated four models:
   - **Ridge Regression** (rrBLUP-like)
   - **Random Forest**
   - **XGBoost**
   - **PyTorch 1D-CNN**
5. **Explainability (GWAS vs. SHAP):** Computed out-of-fold TreeSHAP values to measure allele effect direction and rank consensus against MLM ($Q+K$) GWAS hits.
6. **Exploratory Candidate Gene Lookup:** Queried the live **Ensembl Plants REST API** (`Zm-B73-REFERENCE-NAM-5.0`) within a ±50 kb window around top prioritized SNPs.

---

## Multi-Trait Results Summary

| Metric | Flowering Time (`dpoll`) | Ear Height (`EarHT`) |
|---|---|---|
| **Matched Lines ($n$)** | 276 | 279 |
| **QC-Filtered SNPs ($p$)** | 2,668 | 2,676 |
| **Pseudo-Heritability ($h^2$)** | **0.759** | **0.507** |
| **$\lambda_{GC}$ (Naive → PCA → MLM)** | 5.749 → 1.712 → **0.976** | 2.966 → 1.615 → **1.001** |
| **Best Model (5-Fold CV)** | **Ridge** ($R^2$ = 0.4771, $r$ = 0.7163, RMSE = 4.0051) | **Ridge** ($R^2$ = 0.2050, $r$ = 0.4926, RMSE = 17.7573) |
| **GWAS vs. SHAP (Spearman $\rho$)** | 0.319 | 0.348 |
| **Top-20 Marker Overlap** | 9 / 20 SNPs (45%) | 10 / 20 SNPs (50%) |

### 5-Fold CV Benchmark Comparison

| Model | `dpoll` Mean $R^2$ | `dpoll` Pearson $r$ | `dpoll` RMSE (days) | `EarHT` Mean $R^2$ | `EarHT` Pearson $r$ | `EarHT` RMSE |
|---|---:|---:|---:|---:|---:|---:|
| **Ridge (rrBLUP-like)** | **0.4771** | **0.7163** | **4.0051** | **0.2050** | **0.4926** | **17.7573** |
| **Random Forest** | 0.4200 | 0.6679 | 4.1647 | 0.1777 | 0.4646 | 18.1087 |
| **XGBoost** | 0.4390 | 0.6725 | 4.0917 | 0.1284 | 0.4304 | 18.6148 |
| **PyTorch 1D-CNN** | −0.2697 | 0.4940 | 6.1698 | −0.0306 | 0.3700 | 20.1128 |

---

## Key Takeaways

- **False-Positive Control:** MLM ($Q+K$) reduced genomic inflation close to the ideal value of 1.00 for both traits (`0.976` for `dpoll`, `1.001` for `EarHT`).
- **Heritability Drives Predictability:** Higher prediction accuracy for `dpoll` ($r = 0.7163$) than `EarHT` ($r = 0.4926$) reflects its higher estimated heritability ($h^2 = 0.759$ vs. $0.507$).
- **Linear Regularization Wins on Small $n \ll p$:** Ridge (rrBLUP-like) consistently outperformed tree-based models and the 1D-CNN, which is expected for polygenic traits on ~276–279 inbred lines.
- **Strong Consensus Signals:** 45–50% of the Top-20 markers overlapped between statistical MLM GWAS and out-of-fold SHAP.
- **Notable Exploratory Nearby Genes (±50 kb, NAM-5.0):**
  - `dpoll`: `HIPP26` (`Zm00001eb130400`, near `PZA00265.6`), `EREB16` (`Zm00001eb250560`, near `PZA00980.1`), `betl-10` (`Zm00001eb142290`, near `PZB02179.5`)
  - `EarHT`: `SR45_2` (`Zm00001eb362580`, 0 bp overlap with `PZA00460.8`), `PSD2` (`Zm00001eb362570`, near `PZA00460.8`), `MCCA_0` (`Zm00001eb031330`, near `an1.5`)

> **Coordinate Note:** The public MDP SNP map uses legacy B73 genome coordinates, whereas the live Ensembl Plants REST API serves `Zm-B73-REFERENCE-NAM-5.0`. Candidate gene lookups are therefore **exploratory** and should be cross-checked by marker sequence/ID on MaizeGDB before claiming exact causal genes.

---

## Repository Structure

```text
Maize-GWAS-ML-Genomic-Prediction/
├── Maize_GWAS_ML_dpoll.ipynb          # Complete pipeline notebook for flowering time
├── Maize_GWAS_ML_EarHT.ipynb          # Complete pipeline notebook for ear height
├── gwas_results_dpoll.csv             # GWAS p-values & FDR (dpoll)
├── gwas_results_EarHT.csv             # GWAS p-values & FDR (EarHT)
├── cv_benchmark_dpoll.csv             # 5-fold CV model metrics (dpoll)
├── cv_benchmark_EarHT.csv             # 5-fold CV model metrics (EarHT)
├── gwas_shap_comparison_dpoll.csv     # MLM GWAS vs. OOF SHAP ranks (dpoll)
├── gwas_shap_comparison_EarHT.csv     # MLM GWAS vs. OOF SHAP ranks (EarHT)
├── candidate_genes_dpoll.csv          # Exploratory NAM-5.0 gene lookup (dpoll)
├── candidate_genes_EarHT.csv          # Exploratory NAM-5.0 gene lookup (EarHT)
└── README.md
