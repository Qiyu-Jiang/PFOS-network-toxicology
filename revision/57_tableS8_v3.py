# -*- coding: utf-8 -*-
import pandas as pd

rows = [
    # gene, tier, structure, blind mean, sd, best box, n boxes, site-focused, contacts(blind pose), pLDDT, note
    ("NOS1", "excluded", "4D1N (+HEM)", -9.099, 0.002, 11, 39, -8.653, 15, "—", "dimer (A–D assembly) box11 −9.239, box22 −9.25"),
    ("OSBP2", "prioritized", "AF-Q969R2", -8.900, 0.070, 12, 60, None, 15, "94 (87)", ""),
    ("ACE", "prioritized", "1O86 (+Zn)", -8.830, 0.046, 16, 31, -8.891, 16, "—", "blind pose = lisinopril site (1.0 Å)"),
    ("PARK7", "excluded", "1P5F", -8.765, 0.009, 0, 15, -5.647, 10, "—", "dimer (pdb1) box0 −8.78, box2 −8.67; not at Cys106"),
    ("GAPDHS", "consensus", "AF-O14556", -7.720, 0.030, 26, 27, None, 12, "98 (92)", ""),
    ("REC8", "consensus", "AF-O95072", -7.330, 0.140, 32, 43, None, 11, "90 (76)", ""),
    ("CXXC1", "prioritized", "AF-Q9P0U4", -7.330, 0.050, 38, 41, None, 12, "88 (77)", ""),
    ("COX6B2", "consensus", "AF-Q6YFQ2", -7.110, 0.040, 4, 7, None, 10, "79 (51)", ""),
    ("KIRREL3", "excluded", "AF-Q8IZU9", -6.530, 0.020, 6, 57, None, 12, "88 (79)", ""),
    ("FUS", "prioritized", "6G99 (+Zn, +RNA 5-nt)", -5.592, 0.023, 5, 6, -5.310, 5, "—", "contacts include U1 (RNA)"),
]
df = pd.DataFrame(rows, columns=["Gene", "Tier", "Structure", "Blind_mean", "SD", "Best_box", "N_boxes",
                                  "Site_focused", "Contacts_blind", "Pocket_pLDDT", "Note"])
df.to_csv(r"C:\Users\Administrator\Desktop\PFOS_revision_2026-12\TableS8_docking_final_v3.csv", index=False)
print(df.to_string(index=False))
