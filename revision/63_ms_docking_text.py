# -*- coding: utf-8 -*-
from docx import Document
import re

d = Document(r"C:\Users\Administrator\Desktop\PFOS投稿文件\PLOS_ONE_manuscript.docx")
ps = [p.text.strip() for p in d.paragraphs]
for i, t in enumerate(ps):
    if re.search(r"dock|Vina|receptor|AutoDock", t, re.I) and len(t) > 60:
        print("---", i, "---")
        print(t[:1200])
