from pathlib import Path
import pandas as pd,numpy as np,scipy.sparse as sp
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
o=Path(__file__).resolve().parents[1]/'03result'
plt.rcParams.update({'font.size':14,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
groups=['control','Lu177']
names=['NC','Lu-177']
colors=['#257D89','#CE583B']
def save(fig,name):
    for ext in ['pdf','png']:
        fig.savefig(o/(name+'.'+ext),dpi=350,bbox_inches='tight')
    plt.close(fig)
if __name__=='__main__':
    q=pd.read_csv(o/'qc.csv')
    rows=[]
    fig,ax=plt.subplots(2,3,figsize=(15,8),layout='constrained')
    for i,g in enumerate(groups):
        t=q[q.group==g]
        for stage,y in [('Called',t),('QC pass',t[t.keep])]:
            row=dict(group=g,stage=stage,n=len(y),libraries=1,animals='unknown')
            for k in ['umi','genes','mt']:
                for p in [.01,.05,.5,.95,.99]:
                    row[k+str(p)]=y[k].quantile(p)
            rows.append(row)
        for j,(k,l,cut) in enumerate(zip(['umi','genes','mt'],['UMI','Genes','Mitochondrial %'],[500,300,10])):
            a=ax[i,j]
            bins=np.geomspace(max(t[k].min(),1),t[k].max(),80) if j<2 else np.linspace(0,75,151)
            for y,label,col in [(t,'Called','#999999'),(t[t.keep],'QC pass',colors[i])]:
                a.hist(y[k],bins=bins,histtype='step',color=col,label=label,lw=2)
            if j<2:a.set_xscale('log')
            a.axvline(cut,color='#303030',ls='--')
            a.set(yscale='log',xlabel=l,ylabel=names[i]+' | cells')
            if j==2:a.legend(frameon=False)
    save(fig,'01_QC')
    pd.DataFrame(rows).to_csv(o/'QC_summary.csv',index=False)
    pd.DataFrame([dict(group=g,mt_max=r,min_genes=n,called=len(t),quality=sum((t.mt<=r)&(t.genes>=n)),singlet_pass=sum((t.mt<=r)&(t.genes>=n)&(t.df=='Singlet')),high=sum(t.df.str.startswith('Doublet-H')),low=sum(t.df.str.startswith('Doublet-L'))) for g,t in q.groupby('group') for r in [8,10,15] for n in [200,300,500]]).to_csv(o/'thresholds.csv',index=False)
    fig,a=plt.subplots(figsize=(8,4))
    a.plot(range(1,51),100*np.loadtxt(o/'variance.txt'),'.-',color=colors[0])
    a.axvline(30,ls='--',color=colors[1])
    a.set(xlabel='Principal component',ylabel='Explained variance (%)')
    save(fig,'02_PCA')
