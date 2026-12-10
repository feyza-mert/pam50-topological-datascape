# Topological Manifold & Functional Characterization of TCGA Breast Cancer Subtypes (PAM50)

![R](https://img.shields.io/badge/R-%3E%3D4.2-276DC3?style=flat-square&logo=r&logoColor=white)
![Python](https://img.shields.io/badge/Python-3.10+-3776AB?style=flat-square&logo=python&logoColor=white)
![Cohort](https://img.shields.io/badge/TCGA--BRCA-1%2C231%20Samples-1F4E78?style=flat-square)
![Domain](https://img.shields.io/badge/Computational%20Oncology-Topological%20Data%20Analysis-2CA02C?style=flat-square)

**Authors:** **Feyza Mert**, **Yuna David**, **Mélissa Prévost**, **Charlotte Delaroche** — *M2 Bioinformatics, Nantes Université*

**Geometric and topological dissection of the 50-gene PAM50 transcriptomic space across 1,231 TCGA breast cancer samples, combining 3D PCA convex hulls, 50D geodesic manifold distances, UpSet intersection profiling, Gene Ontology (`GO:BP`) pathway alignment, and topological label inference.**

---

## Scientific Overview

Discrete molecular classifications (`Luminal_A`, `Luminal_B`, `Basal_like`, `HER2_enriched`, `normal_like`) often obscure continuous phenotypic transitions and hybrid tumor states. Using a topological *Datascape* approach on **521 reference labeled samples** and **710 unlabeled TCGA samples**, this pipeline:

1. **Constructs a shared low-dimensional and geodesic manifold** via 3D PCA projection paired with 50D k-NN geodesic distances (`src/01_pca_geodesic_manifold.R`).
2. **Quantifies subtype boundaries and overlaps** through 3D convex hulls and pairwise intersection matrices (`src/02_convex_hulls_overlap.R`).
3. **Maps all 18 multi-subtype intersection configurations (`A`–`R`)** using an annotated UpSet framework with a statistical power cutoff at $n \ge 19$ (`src/03a_upset_nomenclature.R`, `src/03b_upset_annotations.R`), exported to interactive network graphs (`results/network/graphe_gephi_lite.gexf`).
4. **Aligns functional Gene Ontology (`GO:BP`) enrichment 1-to-1 with the UpSet order (`A`–`G`)** (`src/04a_go_heatmaps_aligned_upset.R`, `src/04b_go_unlabeled_validation.R`).
5. **Infers and biologically validates PAM50 labels for the 710 unlabeled samples** using convex hull membership and geodesic shortest paths (`src/05_unlabeled_inference_710.R`).

---

## Key Results

### 1. Topological Intersection Architecture (Reference Cohort, $n = 521$)

Across 18 observed envelope combinations (`A`–`R`), **7 major categories ($n \ge 19$)** capture **87.1% (454/521)** of the reference cohort:

| Code | Topological Category | Structure | $n$ | Share (%) | Color |
| :---: | :--- | :--- | :---: | :---: | :---: |
| **A** | `Luminal_A` (pure) | Core (1 hull) | 170 | 32.63% | `#1F4E78` |
| **B** | `Basal_like` (pure) | Core (1 hull) | 77 | 14.78% | `#D62728` |
| **C** | `Luminal_A ∩ Luminal_B` | Hybrid (2 hulls) | 71 | 13.63% | `#2CA02C` |
| **D** | `Luminal_B` (pure) | Core (1 hull) | 68 | 13.05% | `#9467BD` |
| **E** | `Luminal_A ∩ Basal_like` | Hybrid (2 hulls) | 26 | 4.99% | `#E6AB02` |
| **F** | `Luminal_B ∩ HER2_enriched` | Hybrid (2 hulls) | 23 | 4.41% | `#17BECF` |
| **G** | `HER2_enriched` (pure) | Core (1 hull) | 19 | 3.65% | `#FF7F0E` |
| **H–R** | Minor intersections ($n < 19$) | Excluded (low power) | 67 | 12.86% | `#666666` |

> **Major Finding:** The hybrid intersection **`C` (`Luminal_A ∩ Luminal_B`, $n = 71$)** exceeds the pure **`D` (`Luminal_B`, $n = 68$)** core, supporting a continuous proliferative gradient between luminal subtypes rather than discrete clusters.

<p align="center">
  <img src="results/figures/fig3_upset_topology_521.png" alt="UpSet Topology 521 Reference Cohort" width="90%">
</p>

---

### 2. Pathway Activity Across the A → G Topological Gradient

Aligning mean Z-scores of core PAM50 biological pathways directly underneath the UpSet categories demonstrates coherent transcriptional transitions:

- **Pure `Luminal_A` (`A`):** High hormone receptor activity (`+0.51`) and strong cell-cycle repression (`-0.86`).
- **Hybrid `LumA ∩ LumB` (`C`):** Preserves luminal hormone signaling (`+0.55`) while exiting proliferative quiescence (`-0.04` vs `-0.86` in `A` and `+0.55` in `D`).
- **Hybrid `LumB ∩ HER2` (`F`) → Pure `HER2` (`G`):** Progressive activation of `ERBB2/HER2` signaling (`+0.70` to `+1.42`).

<p align="center">
  <img src="results/figures/fig4_go_zscore_heatmap_A_to_G.png" alt="Pathway Z-score Heatmap A to G" width="90%">
</p>

---

### 3. Topological Inference & Biomarker Validation on Unlabeled Samples ($n = 710$)

Combining 3D convex hull membership with 50D geodesic nearest-neighbor inference reclassifies the 710 unlabeled TCGA samples (**59.4%** `Luminal_A`, **15.8%** `Basal_like`). Independent canonical marker expression validates the biological consistency of predicted labels:

- **Predicted `Luminal_A` ($n = 422$):** Positive `ESR1` (`+0.35`) and `PGR` (`+0.44`), strongly repressed `MKI67` (`-0.68`).
- **Predicted `Basal_like` ($n = 112$):** Repressed hormone receptors (`ESR1 = -1.65`, `PGR = -1.39`), elevated proliferation (`MKI67 = +0.65`) and basal cytokeratin (`KRT5 = +0.70`).

<p align="center">
  <img src="results/figures/fig6c_unlabeled_710_biomarkers.png" alt="Biomarker Validation 710 Unlabeled" width="85%">
</p>

---

## Repository Structure

```text
pam50-topological-datascape/
├── environment/
│   └── requirements_R.txt               # Required R packages
├── src/
│   ├── 00_prepare_pam50_cohort.py       # Data preprocessing & TCGA cohort formatting
│   ├── 01_pca_geodesic_manifold.R       # 3D PCA & 50D geodesic distance computation
│   ├── 02_convex_hulls_overlap.R        # 3D convex hulls & overlap matrices
│   ├── 03a_upset_nomenclature.R         # Official A-R topological classification
│   ├── 03b_upset_annotations.R          # Publication-ready annotated UpSet figure
│   ├── 04a_go_heatmaps_aligned_upset.R  # Aligned GO:BP Z-score & enrichment heatmaps
│   ├── 04b_go_unlabeled_validation.R    # GO profiling on unlabeled Basal-like samples
│   └── 05_unlabeled_inference_710.R     # Geodesic/hull inference & biomarker validation
├── data/processed/                      # Cleaned expression matrix, PCA coords & hull tables
└── results/
    ├── figures/                         # Final figures (PCA, convex hulls, UpSet, GO, 710 validation)
    ├── network/                         # Gephi Lite GEXF graph, node/edge tables & network render
    └── tables/                          # Final nomenclature, enrichment & prediction CSVs
```

---

## Reproducibility

```bash
git clone https://github.com/feyza-mert/pam50-topological-datascape.git
cd pam50-topological-datascape

# Install R dependencies
Rscript -e 'install.packages(readLines("environment/requirements_R.txt"), repos="https://cloud.r-project.org")'

# Run UpSet topology and aligned GO pathway heatmaps
Rscript src/03a_upset_nomenclature.R
Rscript src/03b_upset_annotations.R
Rscript src/04a_go_heatmaps_aligned_upset.R
```

---

## Team & Contributions

Collaborative Master 2 Bioinformatics research project (Nantes Université):

- **Yuna David** — Data preprocessing, 3D PCA manifold projection, 50D geodesic distance computation (`src/00_*`, `src/01_*`), and cross-module technical support.
- **Mélissa Prévost** — 3D convex hull modeling, subtype overlap matrices (`src/02_*`), and final visual assembly.
- **Charlotte Delaroche** — Gephi Lite topological network construction (`results/network/`), core-vs-boundary differential gene analysis, and Gene Ontology (g:Profiler) enrichment profiling (`src/04b_*`).
- **Feyza Mert** — Topological UpSet architecture (`A`–`R`), statistical cutoff harmonization ($n \ge 19$), 1-to-1 UpSet-aligned GO pathway heatmaps (`src/03a_*`, `src/03b_*`, `src/04a_*`), and geodesic/hull label inference with biomarker validation on the 710 unlabeled cohort (`src/05_*`).
