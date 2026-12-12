# CAZ-Microbiome

Scripts (bash and R) for the gut microbiome analysis of the CAZ study: shotgun metagenomics of stool from children (1–15 years) given azithromycin or placebo, sampled on day 1, day 4 and day 180.

**Author:** Md Naiem Hossain, Research Officer, icddr,b

## Study overview

| | |
| --- | --- |
| Groups | Azithromycin (n = 135), Placebo (n = 126) |
| Time points | D01, D04, D180 (781 sequenced samples) |
| Age groups | 1–4 years, ≥5 years |
| Taxonomic profiling | Kraken2 + Bracken (bacterial reads) |
| Strain-level profiling | StrainGE (StrainGST, StrainGR) for *Escherichia coli* |

## Repository structure

```
CAZ-Microbiome/
├── 00_Kraken2_Bracken/          Bash (HPC): filter Kraken2 reports to bacteria; Bracken per level; merge into abundance matrices
├── 00_Metadata/                 Merge treatment codes with household and index-case metadata
├── 01_Phylum/                   Phylum-level abundance and stacked bar plots
├── 02_Family/                   Family-level analysis, overall and by age group
├── 03_Genus/                    Genus-level abundance and plots
├── 04_Species/
│   ├── 1_Abundance/             Species phyloseq object; Enterobacteriaceae species profiles
│   ├── 2_Alpha_Diversity/       Richness, Shannon, Simpson by treatment, day, age group and household type; mixed models
│   ├── 3_Beta_Diversity/        Bray–Curtis PCoA, PERMANOVA, age-stratified and metadata-adjusted models
│   └── 4_Differential_Abundance/ LEfSe overall, day-wise and by age group, with heatmaps and dot plots
├── 05_Strain_Analysis/
│   ├── StrainGE/                StrainGST summaries and figures; NCBI names of reference genomes
│   └── StrainGR/                Strain persistence/replacement and longitudinal statistics (run_all.R)
└── 06_Utilities/                Helper functions: stacked bars, longitudinal heatmaps, MicrobiomeStat conversion
```

Scripts inside each folder are numbered in the order they are run. Start with `00_Kraken2_Bracken` on the HPC to build the phylum, family, genus and species matrices, then run the R scripts.

## Methods

- **Taxonomic profiling:** Kraken2 reports filtered to the bacterial subtree; Bracken re-estimation (read length 150) at phylum, family, genus and species level; `combine_bracken_outputs.py` to merge samples
- **Diversity:** `phyloseq::estimate_richness()`; Wilcoxon tests with Bonferroni correction; linear mixed models (`lme4`, `lmerTest`)
- **Community composition:** Bray–Curtis distance, PCoA, PERMANOVA (`vegan::adonis2`)
- **Differential abundance:** LEfSe (`microbiomeMarker::run_lefse`)
- **Strain tracking:** StrainGE (StrainGST, StrainGR)
- **Visualization:** ggplot2, ComplexHeatmap, patchwork, ggalluvial

## Requirements

- **HPC (bash):** Kraken2, Bracken, Python 3
- **R (≥ 4.3)** with: `phyloseq`, `vegan`, `microbiomeMarker`, `MicrobiomeStat`, `dplyr`, `tidyr`, `tibble`, `stringr`, `ggplot2`, `ggpubr`, `rstatix`, `patchwork`, `ComplexHeatmap`, `circlize`, `lme4`, `lmerTest`, `emmeans`, `ggalluvial`

## Notes

- Scripts use absolute paths from the original analysis machine and HPC. Edit the paths at the top of each script before running.
- Participant data, metadata and sequencing outputs are not included.
