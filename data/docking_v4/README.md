# Blind docking records (AutoDock Vina 1.2.7)

This folder is the record behind Table 4, Fig 6, S8 Table and S14 Table of the manuscript.

## Inputs
- Ligand: PFOS sulfonate (charge -1), `data/docking/pfos_ligand.pdbqt`.
- Receptors: AlphaFold DB models (pLDDT >= 70 boxes) for the six AF targets (OSBP2, GAPDHS, REC8, CXXC1, COX6B2, KIRREL3);
  PDB structures for NOS1 (4D1N, with HEM), ACE (1O86, with Zn), PARK7 (1P5F), FUS (6G99, with Zn and RNA 5-mer).
- Blind boxes: 26 A boxes on an 18 A grid (PDB receptors) or pLDDT-filtered boxes (AF models); box lists in the two `*_boxes.json` files.

## Settings
- exhaustiveness 32, seeds 42 / 123 / 2024.
- Score of a target = mean of the best blind box across the three seeds; SD = sample SD (n - 1) of those three values.

## Files
- `pdb_tiling_screen.json`, `plddt_screen.json`: single-seed screen of every box (seed 42).
- `pdb_tiling_boxes.json`, `plddt_boxes.json`: box definitions (centre, size).
- `pdb_tiling_top5_3seeds.json`, `plddt_top3_3seeds.json`: three-seed scores for the top boxes.
- `run_record.csv`: the three runs behind each reported value (gene, best box, seed, pose file).
- 30 pose files named `ptop_<gene>_<box>_s<seed>.pdbqt` (reported best box x 3 seeds x 10 targets); each pose file carries its affinity in the `REMARK VINA RESULT` line.

Vina's stdout was not saved at run time; the affinity of every run is recorded both in the pose file header and in the JSON score files.
