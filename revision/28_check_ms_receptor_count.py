# -*- coding: utf-8 -*-
import re
from docx import Document

f = r"C:\Users\Administrator\Desktop\PFOS投稿文件\PLOS_ONE_manuscript.docx"
d = Document(f)
t = "\n".join(p.text for p in d.paragraphs)
print("chars", len(t))
for kw in ["eleven", "11 receptor", "ten receptor", "10 receptor", "were docked", "docked", "DNAH1"]:
    for m in re.finditer(kw, t, flags=re.I):
        i = m.start()
        print("[%s] ...%s..." % (kw, t[max(0, i - 120):i + 160].replace("\n", " ")))
        break
