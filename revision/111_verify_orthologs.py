# -*- coding: utf-8 -*-
"""Check Ensembl Compara orthology for the medaka genes used in Table 5 / Fig 7."""
import json, urllib.request

IDS = {
    "dnah10 (used for DNAH1)": "ENSORLG00000002971",
    "osbp2 used (ENSORLG...9198)": "ENSORLG00000009198",
    "osbp2 1:1 (ENSORLG...6598)": "ENSORLG00000006598",
    "cxxc1b used (ENSORLG...14161)": "ENSORLG00000014161",
    "cxxc1 ortholog (ENSORLG...19591)": "ENSORLG00000019591",
    "cox6b2 used (ENSORLG...16425)": "ENSORLG00000016425",
    "cox6b2 other (ENSORLG...24493)": "ENSORLG00000024493",
    "rec8b used": "ENSORLG00000026539",
    "gapdhs used": "ENSORLG00000006033",
    "ace used A": "ENSORLG00000004282",
    "ace other B": "ENSORLG00000004312",
    "park7": "ENSORLG00000004285",
    "nos1": "ENSORLG00000001050",
    "kirrel3": "ENSORLG00000027086",
}


def get(u):
    req = urllib.request.Request(u, headers={"Content-Type": "application/json"})
    return json.loads(urllib.request.urlopen(req, timeout=120).read())


for label, gid in IDS.items():
    url = "https://rest.ensembl.org/homology/id/oryzias_latipes/%s?content-type=application/json" % gid
    try:
        d = get(url)
        hs = d["data"][0]["homologies"]
        tgt = [(h["type"], h["target"]["id"], h["target"].get("taxon_id")) for h in hs if h["type"].startswith("ortholog")]
        print("%-36s %s" % (label, gid))
        for t in tgt[:12]:
            print("    ", t)
        if not tgt:
            print("     (no orthologues)")
    except Exception as e:
        print(label, "ERR", e)
