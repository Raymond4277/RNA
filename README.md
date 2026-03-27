# RNA
For GEO or single cell RNA.

## AMP1 最小可行版（PRDM1 in RA/OA T-cell subsets）

這個 repo 現在提供一個可直接執行的 R pipeline：

- 載入 AMP1 viewer 的 `matrix/meta/dimnames`
- 自動偵測 `RA/OA` 欄位、T-cell subset 欄位（可手動覆寫）
- 先只分析 `SC-T1/SC-T2/SC-T3`
- 輸出 PRDM1 baseline 統計（group+subset、donor 一致性）
- 產出 Geneformer 可用的 `.h5ad`（包含 `n_counts`、`ensembl_id`）

## 1) 先抓 AMP1 資料（Git LFS）

```bash
git lfs install
git clone https://github.com/immunogenomics/amp_phase1_ra_viewer.git
git -C amp_phase1_ra_viewer lfs pull
```

## 2) 執行 pipeline

```bash
Rscript scripts/amp1_minimal_pipeline.R \
  --repo-dir amp_phase1_ra_viewer/data \
  --out-prefix amp1_tcells
```

> 如果自動偵測欄位失敗，請手動指定：

```bash
Rscript scripts/amp1_minimal_pipeline.R \
  --repo-dir amp_phase1_ra_viewer/data \
  --subset-col <your_subset_column> \
  --group-col <your_group_column> \
  --donor-col <your_donor_column> \
  --out-prefix amp1_tcells
```

## 3) 主要輸出

- `amp1_tcells_prdm1_group_subset_median.csv`
- `amp1_tcells_prdm1_group_subset_detection.csv`
- `amp1_tcells_prdm1_donor_group_subset_median.csv`
- `amp1_tcells_for_geneformer.h5ad`
- `amp1_tcells_manifest.csv`

## 參數重點

- `--subset-values` 預設：`SC-T1,SC-T2,SC-T3`
- `--prdm1-gene` 預設：`PRDM1`
- `--skip-ensembl-map`：若 rownames 已是 Ensembl，可跳過 symbol→Ensembl
