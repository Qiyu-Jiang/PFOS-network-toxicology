# -*- coding: utf-8 -*-
import pandas as pd

rows = [
    # gene, tier, structure, box, best, mean, sd, contacts, plddt_mean, plddt_min
    ("OSBP2", "Network-prioritized", "AF-Q969R2 (v6)", "pLDDT tiling (60 boxes, 26 Å; top-3)", -8.949, None, None, 15, 94, 87),
    ("ACE", "Network-prioritized", "PDB 1O86 (+Zn)", "lisinopril site, 25 Å", -8.938, -8.891, 0.069, 16, None, None),
    ("NOS1", "Excluded", "PDB 4D1N (+HEM)", "HEM site (chain A), 22 Å", -8.670, -8.653, 0.020, 14, None, None),
    ("GAPDHS", "Consensus", "AF-O14556 (v6)", "pLDDT tiling (27 boxes; top-3)", -7.751, None, None, 12, 98, 92),
    ("REC8", "Consensus", "AF-O95072 (v6)", "pLDDT tiling (43 boxes; top-3)", -7.479, None, None, 11, 90, 76),
    ("CXXC1", "Network-prioritized", "AF-Q9P0U4 (v6)", "pLDDT tiling (41 boxes; top-3)", -7.387, None, None, 12, 88, 77),
    ("COX6B2", "Consensus", "AF-Q6YFQ2 (v6)", "pLDDT tiling (7 boxes; top-3)", -7.148, None, None, 10, 79, 51),
    ("KIRREL3", "Excluded", "AF-Q8IZU9 (v6)", "pLDDT tiling (57 boxes; top-3)", -6.555, None, None, 12, 88, 79),
    ("PARK7", "Excluded", "PDB 1P5F", "Cys106 site, 22 Å", -5.666, -5.647, 0.017, 8, None, None),
    ("FUS", "Network-prioritized", "PDB 6G99 (model 1, +Zn)", "RNA site, 22 Å", -5.493, -5.310, 0.189, 10, None, None),
    ("DNAH1", "Consensus", "no AF model (4,644 aa)", "not docked", None, None, None, None, None, None),
]
df = pd.DataFrame(rows, columns=["Gene", "Tier", "Structure", "Box", "Best_kcal_mol", "Mean_3seed", "SD",
                                  "Contacts_4A", "Pocket_pLDDT_mean", "Pocket_pLDDT_min"])
df.to_csv(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\TableS8_docking_final.csv", index=False)
print(df.to_string(index=False))
