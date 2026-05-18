# *E. coli* Stress Response: Differential Gene Expression Analysis

## Description

This project analyzes gene expression changes in *Escherichia coli* under three environmental stress conditions — **cold stress**, **heat stress**, and **oxidative stress** — compared to a control group. Using publicly available microarray data from NCBI GEO (dataset [GSE20305](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20305)), the project identifies which genes are significantly up- or down-regulated in response to each stressor.

---

## Methods

| Step | Tool / Package | Description |
|------|---------------|-------------|
| Data retrieval | `GEOquery` | Downloaded microarray expression data from NCBI GEO (GSE20305) |
| Preprocessing | `limma` | Log₂-transformed expression matrix, extracted sample metadata |
| Differential expression | `limma` (eBayes) | Linear model fit with empirical Bayes moderation; FDR-adjusted p-values |
| Contrasts | `makeContrasts` | Each stress condition vs. control (cold, heat, oxidative) |
| Visualization | Base R `plot` | Volcano plots of log fold change vs. −log₁₀(p-value) |
| Data wrangling | `tidyverse` | Filtering and sorting significant genes (adj. p < 0.05) |

**Statistical threshold:** Genes with **FDR-adjusted p-value < 0.05** were considered significantly differentially expressed.

---

## Key Results

- **Cold stress vs. control** (`ecolproject_cold.R`): Identified significantly differentially expressed genes under cold stress. Top genes were ranked by adjusted p-value and visualized in a volcano plot.

- **Heat stress vs. control** (`ecolproject_heat.R`): Identified significantly differentially expressed genes under heat stress, revealing genes involved in heat shock and protein folding responses.

- **Oxidative stress vs. control** (`ecolproject_oxidative.R`): Identified significantly differentially expressed genes under oxidative stress, highlighting genes related to antioxidant defense mechanisms.

Each analysis script outputs:
- Total count of significant DEGs
- Top 10 genes sorted by adjusted p-value
- A volcano plot for visual interpretation

---

## Screenshots

### Cold Stress vs. Control — Volcano Plot
> *Run `ecolproject_cold.R` to generate this plot.*

![Cold Stress Volcano Plot](screenshots/cold_stress_volcano.png)

---

### Heat Stress vs. Control — Volcano Plot
> *Run `ecolproject_heat.R` to generate this plot.*

![Heat Stress Volcano Plot](screenshots/heat_stress_volcano.png)

---

### Oxidative Stress vs. Control — Volcano Plot
> *Run `ecolproject_oxidative.R` to generate this plot.*

![Oxidative Stress Volcano Plot](screenshots/oxidative_stress_volcano.png)

> 📌 **Note:** To add screenshots, save your plots as PNG files and place them in a `screenshots/` folder at the root of this project. Then the images above will render automatically.

---

## Project Structure

```
project_bacteria/
├── ecolproject_cold.R        # Cold stress differential expression analysis
├── ecolproject_heat.R        # Heat stress differential expression analysis
├── ecolproject_oxidative.R   # Oxidative stress differential expression analysis
└── README.md                 # Project documentation
```

---

## Dataset

- **GEO Accession:** [GSE20305](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE20305)
- **Organism:** *Escherichia coli*
- **Platform:** Microarray
- **Conditions:** Cold stress, heat stress, oxidative stress, control

---

## Dependencies

Install the required R packages before running any script:

```r
install.packages("BiocManager")
BiocManager::install("GEOquery")
BiocManager::install("limma")
install.packages("tidyverse")
install.packages("pheatmap")
```
