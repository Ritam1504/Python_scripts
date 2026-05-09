# Comparative Interactomics & Paralog Risk Assessment

This tool automates the analysis of protein-protein interaction (PPI) networks to assess the functional redundancy of paralogs. By calculating the **Jaccard Index** between a target gene and its paralogs, the script classifies the potential "pathogenicity risk" of variants in those genes.



## 🧬 Overview

When a gene undergoes a mutation, its functional impact often depends on whether a **paralog** (a "duplicate" gene) can compensate for its loss. This script:
1.  Fetches physical interactors from the **STRING-DB API**.
2.  Compares the interactomes of a target gene and its paralogs.
3.  Calculates a similarity score (Jaccard Index).
4.  Categorizes the risk based on network overlap.

## 📊 Risk Classification Logic

The script uses a tiered logic based on the overlap of the two protein networks:

| Jaccard Index ($J$) | Classification | Interpretation |
| :--- | :--- | :--- |
| $J < 0.3$ | **High Risk (Unique)** | Minimal overlap; paralog likely cannot compensate for loss. |
| $0.3 \le J \le 0.7$ | **Partial Replacement** | Moderate overlap; some shared biological pathways. |
| $J > 0.7$ | **Low Risk (Redundant)** | High overlap; paralog is likely functionally redundant. |



## 🚀 Getting Started

### Prerequisites
Ensure you have Python installed along with the following libraries:
```bash
pip install pandas requests seaborn matplotlib openpyxl
```

### Input Data
The script expects an Excel file named `Paralogs_all.xlsx`. The sheets should contain:
*   `target_gene`: The primary gene being analyzed.
*   `hsapiens_paralog_associated_gene_name`: A list of associated paralogs.

### Configuration
You can modify the following variables directly in the script:
*   `TAXON_ID`: Default is `9606` (Homo sapiens).
*   `SCORE_THRESHOLD`: Default is `700` (High confidence physical interactions).

## 📂 Output
The script generates `Comparative_Interactomics_Results_Updated.csv`, which includes:
*   **Jaccard Index**: The numerical similarity between the target and paralog.
*   **Classification**: The predicted risk tier.
