"""Figure 1 — bHLH-PAS family retention (matrix) + family tree, composited from
pre-rendered panels bhlhpas_matrix.png (verified) and bhlhpas_family_tree.png."""
import matplotlib.pyplot as plt
from PIL import Image
A=Image.open("bhlhpas_matrix.png"); B=Image.open("bhlhpas_family_tree.png")
fig=plt.figure(figsize=(15,11))
gs=fig.add_gridspec(1,2,width_ratios=[1,1.15],wspace=0.02,top=0.94,bottom=0.01,left=0.01,right=0.99)
for i,(im,lab) in enumerate([(A,"a"),(B,"b")]):
    ax=fig.add_subplot(gs[0,i]); ax.imshow(im); ax.axis("off")
    ax.text(-0.01,1.0,lab,transform=ax.transAxes,fontsize=20,fontweight="bold",va="top")
fig.suptitle("Figure 1.  The bHLH-PAS family is selectively eroded in flatworms, with phylum-wide loss of HIFalpha",
             fontsize=13,fontweight="bold",y=0.975)
fig.savefig("Figure1_bHLHPAS.png",dpi=200,bbox_inches="tight")
