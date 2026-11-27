#!/usr/bin/env python3
"""Stack Figure 2 (a,b) + the exon panel (c) into Figure2_joined.png.
Run figure2_compose.py and exon_structure.py first to produce the inputs."""
import os
from PIL import Image
HERE=os.path.dirname(os.path.abspath(__file__))
fig2=Image.open(os.path.join(HERE,"Figure2_VHL_EGLN.png")).convert("RGB")
exon=Image.open(os.path.join(HERE,"FigS_exon_structure.png")).convert("RGB")
W=fig2.width; er=exon.resize((W,int(exon.height*W/exon.width)),Image.LANCZOS); gap=28
out=Image.new("RGB",(W,fig2.height+gap+er.height),"white")
out.paste(fig2,(0,0)); out.paste(er,(0,fig2.height+gap))
out.save(os.path.join(HERE,"Figure2_joined.png"))
print("wrote Figure2_joined.png", out.size)
