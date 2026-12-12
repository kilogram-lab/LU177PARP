from plots import *
m=pd.read_csv(o/'map.csv')
x=sp.load_npz(o/'log.npz')
f=pd.read_csv(o/'genes.csv')
idx=pd.Index(f.gene)
types=['Tumor-like epithelial','Unresolved ECM / epithelial','T / NK','TAM-rich myeloid','Neutrophil-like','Fibroblast / stroma','Endothelial','Basal epithelial','Skeletal muscle','Mixed lymphoid']
pal=dict(zip(types,['#3776AD','#92B8C8','#008673','#BF5F28','#D52F58','#A97FB4','#7D9132','#D9A327','#583987','#777777']))
ids=[1,0,0,0,2,3,1,0,9,4,5,6,2,7,8]
evidence=['Krt8 Rhox5 Dpt Col3a1','Krt8 Krt18 Rhox5 Top2a','Krt8 Krt18 Rhox5 Ran','Krt8 Krt18 Itga6 Sox9','Cd3d Trac Cd8b1','C1qa Cd74 Adgre1 Lyz2','Krt8 Dpt Col3a1 Cst3','Krt8 Krt18 Rhox5 Ube2c','Nkg7 Il2rb Trac Krt8','S100a8 S100a9 Csf3r Il1b','Col1a1 Dcn Pdgfra','Pecam1 Cdh5 Egfl7','Trac Cd3d Icos','Krt5 Krt14 Krt17','Acta1 Myl1 Tnnt3']
m['type']=[types[ids[c]] for c in m.cl]
for prefix in ['T','TAN']:
    sub=pd.read_csv(o/(prefix+'_sub.csv')).set_index('cell')['sub']
    m[prefix]=m.cell.map(sub)
m.loc[m['T'].notna(),'type']=types[2]
m.loc[m['T']==2,'type']=types[9]
m.loc[m.TAN==2,'type']='Mixed granulocyte'
types.append('Mixed granulocyte')
pal[types[-1]]='#AB9489'
m.to_csv(o/'cells.csv',index=False)
m.groupby(['cl','type','group']).size().to_csv(o/'refined_counts.csv')
m.groupby(['group','vendor','label','cl','type'],dropna=False).size().to_csv(o/'vendor_crosswalk.csv')
for r in ['0.35','1.0']:pd.crosstab(m.cl,m[r]).to_csv(o/('resolution'+r+'.csv'))
genes='Ptprc Cd3d Trac Cd8b1 Nkg7 Ncr1 Cd79a Ms4a1 C1qa Adgre1 Lyz2 Cd74 Csf3r S100a8 S100a9 Ly6g Krt8 Krt18 Rhox5 Sox9 Krt5 Krt14 Col3a1 Dpt Dcn Pdgfra Pecam1 Cdh5 Acta1 Myl1 Mki67 Top2a'.split()
j=idx.get_indexer(genes)
assert min(j)>=0
rows=[]; dots=[]; marks=[]
total=x.sum(0,dtype=np.float64).A1
det=x.getnnz(0)
for c,t in m.groupby('cl'):
    y=x[t.index]
    n=len(t)
    avg=y.sum(0,dtype=np.float64).A1/n
    other=(total-avg*n)/(len(m)-n)
    pct=y.getnnz(0)/n
    a=pd.DataFrame(dict(cl=c,gene=f.gene,id=f['0'],mean_log=avg,delta=avg-other,pct=pct,pct_rest=(det-pct*n)/(len(m)-n)))
    a=a[(a.pct>=.1)&(a.delta>0)].sort_values('delta',ascending=False)
    marks.append(a)
    dots.extend([(c,k,avg[k],pct[k]) for k in j])
    rows.append(dict(cluster=c,type=' | '.join(t.type.unique()),n=n,NC=sum(t.group=='control'),Lu177=sum(t.group=='Lu177'),evidence=evidence[c],top=' '.join(a.gene.head(10)),vendor=t.label.mode()[0],vendor_n=t.label.value_counts().max()))
pd.DataFrame(rows).to_csv(o/'annotation.csv',index=False)
pd.concat(marks).to_csv(o/'markers.csv',index=False)
d=pd.DataFrame(dots,columns=['cl','k','mean','pct'])
fig,a=plt.subplots(figsize=(18,8))
v=a.scatter([genes.index(idx[k]) for k in d.k],d.cl,s=d.pct*270,c=d['mean']/d.groupby('k')['mean'].transform('max').clip(lower=.01),cmap='viridis')
a.set(xticks=range(len(genes)),xticklabels=genes,yticks=range(len(rows)),ylabel='Cluster',title='Lineage markers   |   dot area = fraction detected')
a.tick_params(axis='x',rotation=65)
a.invert_yaxis()
fig.colorbar(v,ax=a,label='Mean log expression / gene maximum',pad=.02)
a.legend([a.scatter([],[],s=p*270,color='gray') for p in [.1,.5,1]],['10%','50%','100%'],ncol=3,loc='lower center',bbox_to_anchor=(.5,-.35),frameon=False)
save(fig,'04_markers')
fig,a=plt.subplots(figsize=(10,8))
for c,t in m.groupby('cl'):
    a.scatter(t.u,t.v,s=2,color=plt.get_cmap('tab20')(c),rasterized=True)
    mid=t[['u','v']].median()
    w=t.loc[((t[['u','v']]-mid)**2).sum(axis=1).idxmin()]
    a.text(w.u,w.v+(.65 if c>=13 else 0),str(c),ha='center',va='center',bbox=dict(fc='white',ec='none',alpha=.85,boxstyle='round,pad=.15'))
a.set(xlabel='UMAP 1',ylabel='UMAP 2',title=f'Joint atlas   |   Leiden 0.6   |   {len(m):,} cells')
save(fig,'03_clusters')
fig,axes=plt.subplots(1,2,figsize=(17,8),sharex=True,sharey=True)
for g,name,a in zip(groups,names,axes):
    t=m[m.group==g].sample(frac=1,random_state=177)
    a.scatter(t.u,t.v,c=t.type.map(pal),s=3,linewidths=0,rasterized=True)
    a.set(title=f'{name}   |   n = {len(t):,}',xlabel='UMAP 1')
axes[0].set_ylabel('UMAP 2')
fig.subplots_adjust(bottom=.25,wspace=.09)
fig.legend([Line2D([],[],color=pal[k],marker='o',ls='',ms=10) for k in types],types,ncol=4,loc='lower center',frameon=False)
save(fig,'05_groups')
fig,axes=plt.subplots(1,2,figsize=(14,6),sharey=True)
rows=[]
for g,name,a in zip(groups,names,axes):
    t=m[m.group==g]
    counts=t.type.value_counts().reindex(types,fill_value=0)
    p=counts*100/len(t)
    a.barh(types,p,color=list(pal.values()),height=.64)
    for i,k in enumerate(types):
        a.text(p[k]+.5,i,f'{p[k]:.2f}%',va='center',fontsize=13)
        rows.append(dict(group=g,type=k,n=counts[k],all_QC_cells=len(t),percent=p[k]))
    a.set(xlim=(0,65),xlabel='Share of all QC-passing cells (%)',title=f'{name}   |   n = {len(t):,}')
axes[0].invert_yaxis()
pd.DataFrame(rows).to_csv(o/'composition.csv',index=False)
save(fig,'06_composition')
