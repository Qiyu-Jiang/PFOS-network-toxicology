# Network Toxicology Integration of Multi-Database Mining, Machine Learning, and Molecular Docking Computationally Prioritizes Candidate Genes at the Intersection of PFOS Target Networks and Genes Dysregulated in Spermatogenic Dysfunction

Analysis code and result tables for the manuscript:

> **Network Toxicology Integration of Multi-Database Mining, Machine Learning, and Molecular Docking Computationally Prioritizes Candidate Genes at the Intersection of PFOS Target Networks and Genes Dysregulated in Spermatogenic Dysfunction**

This repository corresponds to the **revised** manuscript (December 2026). Revision-era scripts are in `revision/`;
the tables in `results/` are the versions used in the revised manuscript. Pre-revision tables and the earlier
snapshot archive are kept in `archive/` (names prefixed `superseded_`).

The pipeline integrates multi-database target mining (CTD, SwissTargetPrediction, MalaCards, OpenTargets),
PPI network analysis (STRING v12.0, submitted as Ensembl gene identifiers; Louvain modularity),
differential expression of two GEO datasets (GSE45885 human NOA; GSE287960 medaka PFOS exposure),
a frozen multi-seed machine learning consensus pipeline (LASSO + random forest, five fixed seeds: 0, 42, 123,
2024, 31415), and AutoDock Vina molecular docking (blind boxes tiled over ten receptors plus site-focused boxes,
including the FUS zinc-finger RNA-binding pocket).

**Primary output**: a four-gene consensus panel (REC8, DNAH1, GAPDHS, COX6B2), all selected by both algorithms
in 5/5 seeds, with network-prioritized targets (OSBP2, ACE, FUS, CXXC1) reported separately.

## Repository structure

```
code/
  step01_targets/       target & disease gene collection (CTD, mygene, OpenTargets, MalaCards)
  step02_network/       intersection, STRING PPI, topology, Louvain modules, enrichment
  step03_geo_ml/        GEO processing, DEG analysis, LASSO/RF, cross-species comparison
  step04_docking/       receptor/ligand preparation, Vina docking, FUS site-specific docking
  step06_qc/            QC and reproducibility scripts; outputs in results/
revision/               scripts added or replaced during revision (network rebuild from Ensembl IDs,
                        STRING 0.7 sensitivity, ortholog retrieval, CTD species breakdown, docking v4,
                        nested cross-validation, background-restricted enrichment)
results/                result tables of the revised manuscript
                          TableS1_intersection_genes.csv
                          TableS2_GSE45885_DEG_full.csv
                          TableS3_medaka_limma.csv
                          TableS3b_medaka_stratified_summary.csv
                          TableS3c_testable_orthologs.csv
                          TableS4_PPI_topology.csv        343 nodes (Ensembl-ID network)
                          TableS4b_STRING_edges.csv       2,480 edges
                          TableS5_louvain_modules.csv     7 modules
                          TableS6_*.csv                   GO/KEGG for the 389-gene set and for the 108 hub genes
                          TableS7a/b/c_*.csv              seed-level LASSO / RF selection
                          TableS8_docking.csv             10 receptors, blind boxes, 3 seeds
                          TableS10_subtype_composition.csv, TableS11_nested_cv_folds.csv
                          TableS12_*.csv                  0.7 network and background-restricted enrichment
                          TableS13_CTD_IC_sensitivity.csv, TableS13b_species_*.csv
                          TableS14_contact_residues_all10.csv, TableS15_redocking.csv
                          Supplementary_Tables_S1-S15_revision.xlsx   all supplementary tables
data/                   external data descriptions, docking inputs
archive/                superseded pre-revision scripts and tables (superseded_*)
```

## Requirements

Python 3.11+ with:

```
pip install -r requirements.txt
```

Molecular docking additionally requires the AutoDock Vina 1.2.7 executable (place as `bin/vina.exe`) and,
for ligand preparation, `rdkit` and `meeko`.

## Reproduction

Run the steps in numerical order (`step01` -> `step06`); revision-era analyses are in `revision/`.

1. **Step 10 (medaka DEG)** uses the FULL GSE287960 supplementary matrix (22,941 gene rows); use
   `updates_v3/10_deg_medaka_FULL.py`, which verifies gzip integrity before analysis. The revision re-analysed
   this matrix with limma using lineage and dose as factors (`revision/`), not the earlier dose-pooled model.
2. **Machine learning (route A, frozen)**: `updates_v3/11_ml_routeA_frozen.py` re-runs LASSO + random forest
   on the 140 ML candidates (389 intersection ∩ reproduced DEG p < 0.05) with five fixed seeds; consensus = genes
   selected by both algorithms in >= 4/5 seeds. Model performance was re-evaluated within a nested leave-one-out
   cross-validation (candidate selection, five-seed LASSO + RF and model fitting redone inside each training fold;
   `revision/`): accuracy 87.1% (27/31), equal to the majority-class baseline, balanced accuracy 60.7%, AUC 0.83.
   The earlier 5-fold figures (93.5% / 85.6% / AUC 0.94–0.95) are withdrawn: they were affected by information leakage.
3. **Docking**: ten receptors (NOS1, OSBP2, ACE, PARK7, GAPDHS, REC8, CXXC1, COX6B2, KIRREL3, FUS) were docked
   with blind boxes tiled over the receptor (26 Å cubes on an 18 Å grid; pLDDT >= 70 for AlphaFold models) and
   with site-focused boxes at co-crystallised ligand or literature sites; three seeds, exhaustiveness 32, Zn/HEM/RNA
   retained where present. DNAH1 (4,644 aa) has no AlphaFold model and was not docked. The earlier
   geometric-centre boxes are superseded (`revision/`).
4. **CTD filtering** uses MyGene.info taxid=9606 mapping (8,787 human genes); records for the 389 intersection genes
   were additionally broken down by organism from the CTD chemical–gene interaction file (`revision/`, Table S13b).
5. **Figures** were regenerated for the revision (Fig 1, 3, 4, 5, 6, 7; see `revision/`).
6. **Network**: the 389 intersection genes were submitted to STRING v12.0 as Ensembl gene identifiers, because
   gene symbols can resolve to a different gene (VDR resolves to CYP27B1 in STRING); 343 nodes, 2,480 edges,
   108 hub genes (degree >= 2 x median 8), 7 Louvain modules; at confidence 0.7 the largest connected component
   has 232 nodes and 746 edges (59 hubs).

## Data availability

All external datasets are publicly available (see `data/README.md` for exact files, versions, and download dates).
GEO accessions: GSE45885, GSE287960. A snapshot of the analysis code and result tables is archived on OSF
(https://doi.org/10.17605/OSF.IO/NH6DQ).

## License

MIT (see `LICENSE`). External database content is subject to the respective database policies
(CTD, OpenTargets, MalaCards are cited in the manuscript).

## Citation

If you use this pipeline, please cite the manuscript (citation details will be updated upon publication)
and the underlying databases (CTD, STRING, OpenTargets, AlphaFold DB).

## Revision analyses (2026-12)

Scripts for the revision analyses are in `revision/`: network rebuild from Ensembl gene identifiers and
hub enrichment (S4, S4b, S5, hub KEGG); STRING 0.7 sensitivity and 8,788-target background enrichment (S12);
Ensembl Compara ortholog set and testable orthologues (S3c); medaka limma model with lineage + dose (S3) and
stratified comparisons (S3b); nested leave-one-out cross-validation (S11); subtype and germ-cell composition
analysis (S10); docking redo with hydrogenated receptors, Zn/HEM/RNA retention, blind pLDDT-tiled and
site-focused boxes (S8, S14); redocking validation (S15); CTD interaction-count sensitivity (S13) and
CTD species composition (S13b).
