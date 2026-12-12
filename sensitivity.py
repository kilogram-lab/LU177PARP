from plots import *
from scipy.io import mmread
m=pd.read_csv(o/'cells.csv')
f=pd.Index(pd.read_csv(o/'genes.csv').gene)
pairs=[('Ccl3','Ccr5'),('Ccl4','Ccr5'),('Cxcl9','Cxcr3'),('Cxcl10','Cxcr3'),('Cd274','Pdcd1')]
genes='Ccl3 Ccl4 Cxcl9 Cxcl10 Cd274 Ccr5 Cxcr3 Pdcd1 Lcn2 Csf3r S100a8 Krt8 Rhox5 Gzmb Ifng Prf1'.split()
j=f.get_indexer(genes)
assert min(j)>=0
rows=[];ambient=[]
for g in groups:
    d=o.parent/'01data'/g/g/'2.Basic_analysis/2.1.raw_feature_bc_matrix'
    x=mmread(d/'matrix.mtx.gz').tocsc()
    umi=x.sum(0).A1
    low=(umi>=10)&(umi<=100)
    background=x[:,low].sum(1).A1
    del x
    for gene,k in zip(genes,j):
        ambient.append(dict(group=g,gene=gene,low_droplets=sum(low),background_cpm=1e6*background[k]/background.sum()))
    t=m[m.group==g]
    b=pd.Index(pd.read_csv(o/(g+'.csv')).barcode)
    raw=sp.load_npz(o/(g+'.npz'))[j,:].T.tocsr()
    for label,sel,target in [('TAN',t.TAN.isin([0,1]),800),('CD8',t['T']==0,1200)]:
        for mode in ['all','matched']:
            a=t[sel]
            if mode=='matched':a=a[a.umi>=target]
            y=raw[b.get_indexer(a.barcode)].toarray()
            if mode=='matched':
                from scipy.stats import hypergeom
                prob=hypergeom.sf(0,a.umi.to_numpy()[:,None],y,target)
            else:prob=(y>0).astype(float)
            for gene,p in zip(genes,prob.mean(0)):
                rows.append(dict(group=g,lineage=label,mode=mode,n=len(a),gene=gene,detected_pct=p*100))
pd.DataFrame(ambient).to_csv(o/'background.csv',index=False)
s=pd.DataFrame(rows)
s.to_csv(o/'matched_detection.csv',index=False)
q=s.set_index(['group','lineage','mode','gene']).detected_pct
pairtable=pd.DataFrame([dict(group=g,mode=r,ligand=l,receptor=k,TAN_pct=q[g,'TAN',r,l],CD8_pct=q[g,'CD8',r,k]) for r in ['all','matched'] for l,k in pairs for g in groups])
pairtable.to_csv(o/'pairs.csv',index=False)
print(pairtable.round(2).to_string(index=False))
fig,axes=plt.subplots(1,2,figsize=(13,5),layout='constrained')
for a,(col,title) in zip(axes,[('TAN_pct','Neutrophil-like | ligand'),('CD8_pct','CD8 T-like | receptor')]):
    for i,g in enumerate(groups):
        t=pairtable[(pairtable.group==g)&(pairtable['mode']=='all')]
        a.barh(np.arange(len(t))+.36*(i-.5),t[col],height=.35,color=colors[i],label=names[i])
    a.set(yticks=range(len(t)),yticklabels=[l+' / '+k for l,k in pairs],xlabel='Transcript detected (%)',title=title,xlim=(0,85 if col=='TAN_pct' else 30))
    a.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.15),ncol=2)
    a.invert_yaxis()
save(fig,'09_pairs')
