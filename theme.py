"""Shared NPG-inspired palette, figure order and export settings."""
from pathlib import Path
from matplotlib.colors import LinearSegmentedColormap
import matplotlib.pyplot as plt
import pandas as pd
NPG='#E64B35 #4DBBD5 #00A087 #3C5488 #F39B7F #8491B4 #91D1C2 #DC0000 #7E6148 #B09C85'.split()
colors=[NPG[1],NPG[0]]
cell_colors=dict(zip(['Tumor-like epithelial','Unresolved ECM / epithelial','T / NK','TAM-rich myeloid','Neutrophil-like','Fibroblast / stroma','Endothelial','Basal epithelial','Skeletal muscle','Mixed lymphoid','Mixed granulocyte'],[NPG[i] for i in [3,5,2,4,7,6,1,8,9]]+['#707780','#C2C6CA']))
seq=LinearSegmentedColormap.from_list('NPGblue',['#F3FBFD',NPG[1],NPG[3]])
div=LinearSegmentedColormap.from_list('NPGdiv',[NPG[3],NPG[1],'white',NPG[4],NPG[0]])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':15,'axes.titlesize':18,'axes.titlepad':12,'axes.labelsize':15,'legend.fontsize':13,'legend.frameon':False,'legend.columnspacing':1.2,'legend.handletextpad':.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#52606E','text.color':'#172C42','axes.labelcolor':'#172C42','axes.titlecolor':'#172C42','pdf.fonttype':42,'figure.facecolor':'white','axes.facecolor':'white','savefig.facecolor':'white'})
order='QC PCA clusters markers groups composition immune states identity programs sources Lcn2_source Lcn2_depth Lcn2_context Lcn2_receptors Lcn2_stroma Lcn2_TAM overview pairs chromosomes repair repair_matched'.split()
def filename(key):
    return f'{order.index(key)+1:02d}_{key}'
figdir=Path(__file__).resolve().parents[1]/'03result'/'Figures_NPG'
figdir.mkdir(exist_ok=True)
def save(fig,name):
    key=Path(name).name.split('_',1)[1]
    if key=='repair' and name.startswith('round2'):key='repair_matched'
    for ext in ['pdf','png']:
        fig.savefig(figdir/(filename(key)+'.'+ext),dpi=350,bbox_inches='tight',pad_inches=.16)
    plt.close(fig)
