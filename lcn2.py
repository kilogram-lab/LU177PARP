"""Descriptive Lcn2 analyses. All denominators refer to QC-passing cells."""
from lineage import *
from scipy.stats import hypergeom
out=o/'LCN2'
out.mkdir(exist_ok=True)
genes='Lcn2 Slc22a17 Lrp2 Ccl3 Ccl4 Cstb Hilpda Vegfa Hmox1 Fth1 Ftl1 Slc40a1 Tfrc Atf4 Ddit3 Asns Trib3 Chac1 Ifit1 Isg15 Cxcl9 Cxcl10 Il6 Mrc1 Folr2 C1qa Adgre1 Cd274 Arg1 Spp1 Ly6c2'.split()
j=f.get_indexer(genes)
assert min(j)>=0
r=[]
for g in groups:
    a=m[m.group==g]
    b=pd.Index(pd.read_csv(o/(g+'.csv')).barcode)
    ix=b.get_indexer(a.barcode)
    assert min(ix)>=0
    raw=sp.load_npz(o/(g+'.npz'))[j,:].T.tocsr()[ix]
    r.append(pd.DataFrame(raw.toarray(),columns=genes,index=a.index))
y=pd.concat(r).sort_index()
assert y.index.equals(m.index)
t=m[['cell','state','cl','group','umi','mt','genes','u','v']].join(y)
gates=pd.read_csv(d/'myeloid_cells.csv').set_index('cell')
t=t.join(gates[['gate','strict','Epi_n']],on='cell')
t['source']=t.state.replace({'Tumor-like epithelial':'Core','Unresolved ECM / epithelial':'C0/C6','Fibroblast / stroma':'Stroma','T0':'CD8-like','C5':'TAM-rich'})
t.loc[t.state.isin(['T1','T2','T3','T4','T5']),'source']='Other lymphoid'
bg=pd.read_csv(o/'background.csv').query("gene=='Lcn2'").set_index('group').background_cpm
summary=[]
for (g,k),a in t.groupby(['group','source']):
    w=t[t.group==g]
    for gene in ['Lcn2','Slc22a17','Lrp2']:
        summary.append(dict(group=g,source=k,gene=gene,n=len(a),positive=sum(a[gene]>0),pct=100*(a[gene]>0).mean(),counts=a[gene].sum(),cpm=1e6*a[gene].sum()/a.umi.sum(),share=100*a[gene].sum()/max(1,w[gene].sum()),median=a[gene].median()))
s=pd.DataFrame(summary)
s.to_csv(out/'sources.csv',index=False)
print(s[s.source.isin(['N0','TAM-rich','CD8-like','Stroma','Core','C0/C6'])].round(3).to_string(index=False))
def bars(ax,labels,vals,title,xlabel):
    for i,g in enumerate(groups):
        ax.barh(np.arange(len(labels))+.36*(i-.5),vals[g],.34,color=colors[i],label=names[i])
    ax.set(yticks=range(len(labels)),yticklabels=labels,title=title,xlabel=xlabel)
    ax.invert_yaxis()
def legend(ax):
    ax.legend(loc='upper center',bbox_to_anchor=(.5,-.16),ncol=2)
def matrix(gene,metric,keys):
    return s[s.gene==gene].pivot(index='source',columns='group',values=metric).loc[keys]
keys=['N0','N1','N2','TAM-rich','Core','C0/C6','Stroma','CD8-like']
fig,axes=plt.subplots(1,3,figsize=(18,6),layout='constrained')
for ax,metric,title,xlabel in zip(axes,['share','pct','cpm'],['Lcn2 contribution','Lcn2 detection','Pooled expression'],['Share of Lcn2 UMIs (%)','Positive cells (%)','Lcn2 CPM']):
    bars(ax,keys,matrix('Lcn2',metric,keys),title,xlabel)
legend(axes[1])
save(fig,'new_Lcn2_source')
rows=[]
for g in groups:
    a=t[(t.source=='N0')&(t.group==g)]
    subsets={'All N0':a,'Gran 1+':a[a.gate==True],'Gran 2+':a[a.strict==True],'Epithelial panel negative':a[a.Epi_n==0],'Trim top 5%':a.nsmallest(int(.95*len(a)),'Lcn2'),'N1':t[(t.source=='N1')&(t.group==g)]}
    for key,h in subsets.items():
        for depth in [500,800,1000]:
            b=h[h.umi>=depth]
            rows.append(dict(group=g,subset=key,n=len(h),median=h.Lcn2.median(),depth=depth,eligible=len(b),observed_pct=100*(h.Lcn2>0).mean(),two_pct=100*(h.Lcn2>=2).mean(),five_pct=100*(h.Lcn2>=5).mean(),expected_pct=100*hypergeom.sf(0,b.umi,b.Lcn2,depth).mean(),cpm=h.Lcn2.sum()*1e6/h.umi.sum(),low_umi_cpm=bg[g],ratio=(h.Lcn2.sum()*1e6/h.umi.sum())/bg[g]))
a=pd.DataFrame(rows)
a.to_csv(out/'sensitivity.csv',index=False)
z=a[a.depth==800]
print(z.round(2).to_string(index=False))
fig,axes=plt.subplots(1,2,figsize=(15,6),layout='constrained')
for ax,key,title in zip(axes,['two_pct','expected_pct'],['At least 2 Lcn2 UMIs','Expected detection at 800 UMI']):
    bars(ax,list(subsets),z.pivot(index='subset',columns='group',values=key).loc[list(subsets)],title,'Cells (%)')
    ax.set_xlim(0,100)
legend(axes[0])
save(fig,'new_Lcn2_depth')
# Control for the compositional effect of abundant Lcn2 by using non-Lcn2 depth.
t['other']=t.umi-t.Lcn2
for label,gs in {'ISR':'Atf4 Ddit3 Asns Trib3 Chac1','Iron':'Fth1 Ftl1 Hmox1 Slc40a1 Tfrc','IFN':'Ifit1 Isg15 Cxcl9 Cxcl10'}.items():
    t[label]=np.log1p(y[gs.split()].div(t.other,axis=0)*1e4).mean(axis=1)
metrics=['Ccl3','Ccl4','Cstb','Hilpda','Vegfa','Hmox1','Atf4','Ddit3','Ifit1','Isg15','ISR','Iron','IFN']
rows=[]
for g in groups:
    a=t[(t.source=='N0')&(t.group==g)].copy()
    a['bin']=pd.cut(a.other,[0,750,1000,1500,2500,np.inf])
    for cut in [1,3,5]:
        a['high']=a.Lcn2>=cut
        b=a.groupby(['bin','high'],observed=True)
        w=b.size().unstack().fillna(0).min(axis=1)
        w=w[w>=3]
        for gene in metrics:
            a['value']=a[gene] if gene in ['ISR','Iron','IFN'] else 100*(a[gene]>0).astype(float)
            v=a.groupby(['bin','high'],observed=True).value.mean().unstack().loc[w.index].mul(w,axis=0).sum()/w.sum()
            rows.append(dict(group=g,cut=cut,metric=gene,weight=w.sum(),low=v[False],high=v[True],delta=v[True]-v[False]))
a=pd.DataFrame(rows)
a.to_csv(out/'context.csv',index=False)
print(a[a.cut==3].round(2).to_string(index=False))
fig,axes=plt.subplots(1,2,figsize=(15,6),layout='constrained',sharex=True)
for g,name,ax in zip(groups,names,axes):
    b=a[(a.group==g)&(a.cut==3)].iloc[:10]
    ax.hlines(np.arange(len(b)),b.low,b.high,color='#9CA7B1',lw=2)
    for col,fill,label in [('low','white','0-2 UMI'),('high',colors[groups.index(g)],'3+ UMI')]:
        ax.scatter(b[col],range(len(b)),color=fill,edgecolor=colors[groups.index(g)],lw=2,s=95,label=label,zorder=3)
    ax.set(yticks=range(len(b)),yticklabels=b.metric,xlim=(-3,103),title=name+'  |  N0 by Lcn2 count',xlabel='Depth-standardized detection (%)')
    ax.invert_yaxis()
    legend(ax)
save(fig,'new_Lcn2_context')
keys=s.source.unique()
keys=matrix('Slc22a17','pct',keys).max(axis=1).sort_values(ascending=False).index
fig,axes=plt.subplots(1,2,figsize=(15,8),layout='constrained')
for ax,gene in zip(axes,['Slc22a17','Lrp2']):
    z=matrix(gene,'pct',keys)
    bars(ax,keys,z,gene,'Detected cells (%)')
    ax.set_xlim(0,z.max().max()*1.4)
    ax.text(.99,.02,'No Lu-177 muscle cells',transform=ax.transAxes,ha='right',va='bottom',fontsize=11)
    for i,g in enumerate(groups):
        for k,(p,n) in enumerate(zip(z[g],matrix(gene,'positive',keys)[g])):
            if pd.notna(n) and n:ax.text(p+z.max().max()*.02,k+.36*(i-.5),f'n={int(n)}',va='center',fontsize=12)
legend(axes[0])
save(fig,'new_Lcn2_receptors')
rows=[]
for g in groups:
    for k in ['TAM-rich','Core','C0/C6','Stroma','N0']:
        a=t[(t.group==g)&(t.source==k)]
        target=800 if k=='N0' else 1500
        b=a[a.umi>=target]
        for gene in genes:
            rows.append(dict(group=g,source=k,gene=gene,n=len(a),eligible=len(b),target=target,positive=sum(a[gene]>0),pct=100*(a[gene]>0).mean(),expected=100*hypergeom.sf(0,b.umi,b[gene],target).mean(),cpm=a[gene].sum()*1e6/a.umi.sum()))
a=pd.DataFrame(rows)
a.to_csv(out/'target_panels.csv',index=False)
z=a[a.source=='TAM-rich'].pivot(index='gene',columns='group',values='expected')
fig,axes=plt.subplots(1,2,figsize=(15,6),layout='constrained')
for ax,ks,title in zip(axes,[['Cxcl9','Cxcl10','Il6','Cd274','Arg1','Spp1','Mrc1','Folr2'],['Hmox1','Slc40a1','Tfrc','Fth1','Ftl1','Atf4','Ddit3','Asns']],['Inflammatory and TAM markers','Iron and stress markers']):
    bars(ax,ks,z.loc[ks],title,'C5 detection at 1,500 UMI (%)')
    print(z.loc[ks].round(2))
legend(axes[0])
save(fig,'new_Lcn2_TAM')
t.to_csv(out/'cell_panel.csv',index=False)
