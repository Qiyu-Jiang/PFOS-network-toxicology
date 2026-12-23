# -*- coding: utf-8 -*-
import pandas as pd

# blind best-of-N boxes: mean +/- SD of the best box (3 seeds)
blind = {
    "NOS1": (-9.099, 0.002, 11, 39),
    "OSBP2": (-8.90, 0.07, 12, 60),
    "ACE": (-8.830, 0.046, 16, 31),
    "PARK7": (-8.765, 0.009, 0, 15),
    "GAPDHS": (-7.72, 0.03, 26, 27),
    "REC8": (-7.33, 0.14, 32, 43),
    "CXXC1": (-7.33, 0.05, 38, 41),
    "COX6B2": (-7.11, 0.04, 4, 7),
    "KIRREL3": (-6.53, 0.02, 6, 57),
    "FUS": (-5.592, 0.023, 5, 6),
}
site = {"ACE": -8.891, "NOS1": -8.653, "PARK7": -5.647, "FUS": -5.310}
tier = {"OSBP2": "prioritized", "ACE": "prioritized", "NOS1": "excluded", "GAPDHS": "consensus",
        "REC8": "consensus", "CXXC1": "prioritized", "COX6B2": "consensus", "KIRREL3": "excluded",
        "PARK7": "excluded", "FUS": "prioritized"}
struct = {"OSBP2": "AF-Q969R2", "ACE": "1O86 (+Zn)", "NOS1": "4D1N (+HEM)", "GAPDHS": "AF-O14556",
          "REC8": "AF-O95072", "CXXC1": "AF-Q9P0U4", "COX6B2": "AF-Q6YFQ2", "KIRREL3": "AF-Q8IZU9",
          "PARK7": "1P5F", "FUS": "6G99 (+Zn)"}
contacts = {"ACE": 16, "NOS1": 14, "OSBP2": 15, "GAPDHS": 12, "CXXC1": 12, "COX6B2": 10, "REC8": 11,
            "KIRREL3": 12, "PARK7": 8, "FUS": 10}
plddt = {"OSBP2": "94 (87)", "GAPDHS": "98 (92)", "REC8": "90 (76)", "CXXC1": "88 (77)",
         "COX6B2": "79 (51)", "KIRREL3": "88 (79)"}

rows = []
for g, (m, sd, box, nb) in blind.items():
    rows.append(dict(Gene=g, Tier=tier[g], Structure=struct[g],
                     Blind_best_of_N_mean=round(m, 3), SD=sd, Best_box=box, N_boxes=nb,
                     Site_focused=site.get(g), Contacts_4A=contacts.get(g), Pocket_pLDDT=plddt.get(g, "—")))
df = pd.DataFrame(rows).sort_values("Blind_best_of_N_mean")
df.to_csv(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\TableS8_docking_final_v2.csv", index=False)
print(df.to_string(index=False))
