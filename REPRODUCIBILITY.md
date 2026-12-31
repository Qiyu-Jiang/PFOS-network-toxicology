# REPRODUCIBILITY.md — Number → Script → Output mapping

Updated 2026-12-31 for the **revised** manuscript. Every key number maps to the outputs listed below.
Revision-era scripts are in `revision/`; pre-revision tables are kept in `archive/` (`superseded_*`).

## Pipeline outputs (revised manuscript)

| Manuscript number | Script | Output file |
|---|---|---|
| 8,788 PFOS targets / 1,053 disease targets / 389 intersection | `step01_targets/*.py` + `step02_network/04_intersection.py` | `results/TableS1_intersection_genes.csv` |
| 343 nodes / 2,480 edges / 108 hubs (degree ≥ 16 = 2× median 8) | `revision/131_rebuild_network.py` | `results/TableS4_PPI_topology.csv`, `results/TableS4b_STRING_edges.csv` |
| 7 modules (M1 = 79–TNF … M7 = 24–TEX11) | `revision/131_rebuild_network.py` | `results/TableS5_louvain_modules.csv` |
| KEGG intersect 129 significant (min 6.0e-11) | `step02_network/06_enrichment.py` | `results/TableS6_KEGG_2021_Human_intersect.csv` |
| KEGG hubs 162 significant (min 3.4e-20) | `revision/132_enrichr_kegg.py`, `revision/135_hub_enrich.py` | `results/TableS6_KEGG_hubs.csv` |
| GO BP 2,446 terms / 210 significant | `step02_network/06_enrichment.py` | `results/TableS6_GO_Biological_Process_2023_intersect.csv` |
| STRING 0.7: 232-node component / 746 edges / 59 hubs | `revision/131_rebuild_network.py` | `results/TableS12_STRING07_topology.csv` |
| Enrichment with 8,788-target and library backgrounds | `revision/` (background scripts) | `results/TableS12_KEGG_8788bg.csv`, `TableS12_GOBP_8788bg.csv`, `TableS12_KEGG_library_bg.csv`, `TableS12_GOBP_library_bg.csv` |
| 1,280 DEG (408↑ / 872↓) | `step03_geo_ml/09_deg_noa.py` (Gemma matrix) | `results/TableS2_GSE45885_DEG_full.csv` |
| 140 ML candidates (389 ∩ p<0.05) | `updates_v3/11_ml_routeA_frozen.py` | `results/TableS7c_seed_stability.csv`, `results/ml_routeA_frozen.json` |
| 4-gene consensus panel 5/5 × 5 seeds | Same | Same |
| Nested LOOCV: 87.1% (27/31), balanced accuracy 60.7%, AUC 0.83 | `revision/` (nested CV scripts) | `results/TableS11_nested_cv_folds.csv` |
| Subtype deltas, BH q, germ-cell score adjustment | `revision/` (subtype scripts) | `results/TableS10_subtype_composition.csv` |
| Medaka limma (~lineage + dose; 22,941 genes): 0 FDR hits; 46/328 nominal | `revision/` (limma scripts) | `results/TableS3_medaka_limma.csv`, `TableS3b_medaka_stratified_summary.csv`, `TableS3c_testable_orthologs.csv` |
| Docking, 10 receptors (blind boxes, 3 seeds) | `step04_docking/*.py` + `revision/` docking scripts | `results/TableS8_docking.csv`, `results/TableS14_contact_residues_all10.csv` |
| Redocking validation (RMSD) | `revision/` (redocking script) | `results/TableS15_redocking.csv` |
| CTD interaction-count sensitivity (≥5/≥10/≥20) | `revision/` | `results/TableS13_CTD_IC_sensitivity.csv` |
| CTD species composition (389 genes; human-only thresholds) | `revision/` | `results/TableS13b_species_summary.csv`, `results/TableS13b_species_by_gene.csv` |

All supplementary tables are also collected in `results/Supplementary_Tables_S1-S15_revision.xlsx`.

## Superseded (pre-revision) numbers — kept in `archive/`

| Pre-revision number | Superseded by |
|---|---|
| 346 nodes / 2,300 edges / 107 hubs (degree ≥ 14) | 343 nodes / 2,480 edges / 108 hubs (degree ≥ 16) |
| 10 modules | 7 modules |
| Hub KEGG 168 significant | 162 significant |
| LOOCV 93.5% / 85.6% / AUC 0.94–0.95 | Nested LOOCV 87.1% / 60.7% / 0.83 |
| Geometric-centre docking boxes | Blind pLDDT-tiled boxes + site-focused boxes |
| "8,787 human targets (taxonomy-filtered)" without species breakdown | Same count; species composition added (S13b) |

## Input data (data/)

| File | Source | Purpose |
|---|---|---|
| `data/CTD_annotated_summary.csv` | CTD base (ctdbase.org, 2026-07-25) | Upstream for 8,787 PFOS targets (taxid 9606) |
| `data/GSE287960_testis_normExpr_DESeq2.tsv.gz` | NCBI GEO GSE287960 | Medaka limma analysis (S3) |
| `data/GSE45885_expression_by_gene_gemma.csv` | Gemma dataset GSE45885 | DEG / ML / Table 3 |
| `data/docking/` | Receptor PDBQT, PFOS ligand, Vina poses and logs | Table 4 |
| `results/TableS3c_testable_orthologs.csv` | Ensembl Compara orthologues | Table 5, Section 3.6 |

## Environment and seeds

- Python 3.11+, scikit-learn v1.5.2, pandas, scipy, statsmodels (see requirements.txt)
- Fixed seeds: 0, 42, 123, 2024, 31415 (ML); Vina deterministic; docking three seeds (42, 123, 2024)

## Database access dates

- CTD base: downloaded 2026-07-25; CTD chemical–gene interaction file 2026-07-30
- GEO GSE45885 and GSE287960: accessed 2026-07/08 (ncbi.nlm.nih.gov/geo)
- Gemma: accessed 2026-08 (gemma.msl.ubc.ca)
- MalaCards: accessed 2026-07 (malacards.org) — export not included in repo; see data/README.md
- OpenTargets: accessed 2026-07 (opentargets.org) — export not included in repo
- SwissTargetPrediction: accessed 2026-07 (swisstargetprediction.ch) — export not included in repo
- STRING v12.0: accessed 2026-12 (string-db.org)
- Ensembl Compara: accessed 2026-12 (rest.ensembl.org)
