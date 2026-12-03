# Amazonian Soil Microbiome — Analytical Pipeline (M.Sc. Thesis)

Reproducible analytical workflow in **R**, **Python**, and **Bash** for evaluating alpha diversity, community composition, edaphic associations, inferred functional profiles, family-level co-abundance networks, exploratory candidate bioindicators, taxonomic verification against type material, and leave-one-plot-out (LOPO) predictive modeling of soil bacterial (`16S rRNA`) and fungal (`ITS2`) communities across secondary forest and cacao (*Theobroma cacao*) and rubber (*Hevea brasiliensis*) monocultures in the Amazonian piedmont of Caquetá, Colombia (CIMAZ Macagual, Universidad de la Amazonia).

---

## Repository Structure

```text
├── Tesis_maestria.Rproj                 # RStudio project root
├── Datos/
│   └── scripts/                         # Master table assembly, curation, and QC validation (Python)
├── Analisis/
│   ├── 00_comun/                        # Package setup, shared parameters, and data loaders (R)
│   ├── Objetivo_1/                      # Alpha diversity (iNEXT), beta diversity (Hellinger/Bray-Curtis), and soil PCA
│   ├── Objetivo_2/                      # Edaphic dbRDA, Mantel/spatial tests, Procrustes, SEM, functional profiles & TestNet
│   ├── Objetivo_3/                      # Generalized IndVal, LOPO stability, RF/L2-LR/SVM classifiers, and DALEX SHAP
│   └── Sensibilidad_adicional/          # Non-rarefied/CLR/BBP02/sand sensitivities, ITS2 run reproducibility, UNITE >=80,
│       │                                # exact global permutation test (1,680 partitions) & BLAST+/MrBayes phylogenies
│       ├── 01_sensibilidad_y_permutacion_global.R
│       ├── 02_reproducibilidad_corridas_ITS2.py
│       └── 03_verificacion_taxonomica_candidatos/
└── Material_exploratorio/               # Complementary exploratory scripts documented for methodological traceability
```

---

## Software Requirements

- **R** (>= 4.3) with packages managed via `Analisis/00_comun/instalar_paquetes.R`:
  - Core multivariate & diversity: `vegan`, `iNEXT`, `permute`, `sf`
  - Functional & network analysis: `piecewiseSEM`, `igraph`, `ggraph`
  - Machine learning & explainability: `ranger`, `glmnet`, `WeightSVM`, `DALEX`
  - Data manipulation & graphics: `data.table`, `ggplot2`, `patchwork`
- **Python** (>= 3.10): `pandas`, `numpy`, `matplotlib`, `biopython` (for table curation, ITS2 run reproducibility, and phylogenetic tree summaries/figures)
- **PICRUSt2** (v2.5+) for external prokaryotic functional prediction (`Analisis/Objetivo_2/R/funcionales_servidor/`)
- **BLAST+** (v2.17+), **MAFFT** (v7.526), and **MrBayes** (v3.2.7) for candidate genus verification against NCBI type material (`Analisis/Sensibilidad_adicional/03_verificacion_taxonomica_candidatos/`)

---

## Execution Order

Open `Tesis_maestria.Rproj` in RStudio (or set the repository root as working directory in R) once the input matrices are placed under `Datos/`:

```r
# 0. Install required R packages (first run only)
source("Analisis/00_comun/instalar_paquetes.R")

# 1. Objective 1: Alpha diversity, beta diversity, taxonomic profiles & soil properties
source("Analisis/Objetivo_1/ejecutar_objetivo_1.R")

# 2. Objective 2: Soil-microbiome associations, spatial control, Procrustes, functional profiles & networks
source("Analisis/Objetivo_2/ejecutar_objetivo_2.R")
source("Analisis/Objetivo_2/ejecutar_mantel.R")
source("Analisis/Objetivo_2/ejecutar_presentacion_funcional.R")

# 3. Objective 3: Exploratory candidate selection (IndVal + LOPO) & out-of-sample classification
source("Analisis/Objetivo_3/ejecutar_objetivo_3.R")

# 4. Additional sensitivity & exact global permutation checks (1,680 balanced partitions)
source("Analisis/Sensibilidad_adicional/01_sensibilidad_y_permutacion_global.R")
```

For run-level `ITS2` technical reproducibility and candidate taxonomic verification (BLAST+ & MrBayes):

```bash
python3 Analisis/Sensibilidad_adicional/02_reproducibilidad_corridas_ITS2.py <PATH_TO_RUN_LEVEL_ASV_TABLE> .
python3 Analisis/Sensibilidad_adicional/03_verificacion_taxonomica_candidatos/01_preparar_consultas.py Datos
```

---

## Author & Affiliation

- **Joan Steven Perdomo Correa**  
  Maestría en Ciencias Biológicas, Facultad de Ciencias Básicas, Universidad de la Amazonia, Florencia – Caquetá, Colombia (2026).

## License

This code repository is released under the **MIT License** (see [`LICENSE`](LICENSE)).
