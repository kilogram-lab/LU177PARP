"""Generate the focused single-cell manuscript figures and numeric supplements."""
from plots import *
import ast
from pathlib import Path
import fitz
from PIL import Image
base=o.parent/'04output'
tables=base/'Tables'
figures=base/'Figures'
for path in [tables,figures]:path.mkdir(parents=True,exist_ok=True)
def export(df,name):
    df.to_csv(tables/(name+'.csv'),index=False,encoding='utf-8-sig',float_format='%.9g')
m=pd.read_csv(o/'cells.csv').set_index('cell')
x=sp.load_npz(o/'log.npz')
f=pd.Index(pd.read_csv(o/'genes.csv').gene)
src=ast.parse(Path(__file__).with_name('focus.py').read_text(encoding='utf-8'))
sets=next(ast.literal_eval(a.value) for a in src.body if isinstance(a,ast.Assign) and getattr(a.targets[0],'id','')=='sets')
u=pd.read_csv(o/'scores.csv').set_index('cell')
ix=m.index.get_indexer(u.index)
assert min(ix)>=0 and m.index.is_unique and u.index.is_unique
core=u.cl.isin([1,2,3,7])
ref=core&(u.group=='control')
assert u['sub'].notna().equals(core)
panels={}; thresholds=[]
for k,v in sets.items():
    j=f.get_indexer(v.split())
    assert min(j)>=0
    vals=x[ix][:,j].toarray()
    np.testing.assert_allclose(vals.mean(1),u[k],atol=1e-6)
    for gene,y in zip(v.split(),vals.T):panels[gene]=y.astype(float)
    q=.67 if k in ['S','G2M'] else .75 if k in ['SSBR','Cycle'] else None
    thresholds.append(dict(module=k,genes=v,NC_core_quantile=q,cutoff=u.loc[ref,k].quantile(q) if q else None))
u=u.join(pd.DataFrame(panels,index=u.index))
export(pd.DataFrame(thresholds),'S1_modules')
qc=pd.read_csv(o/'QC_summary.csv')
qc['retained_percent']=100*qc.n/qc.groupby('group').n.transform('max')
qc['features']=len(f)
qc['raw_barcodes']=[pd.read_csv(o.parent/'01data'/g/g/'2.Basic_analysis/2.1.raw_feature_bc_matrix/barcodes.tsv.gz',header=None).shape[0] for g in groups for _ in range(2)]
qc['joint_n']=len(m)
qc['clusters']=m.cl.nunique()
qc['PC1_30_percent']=100*np.loadtxt(o/'variance.txt')[:30].sum()
export(qc,'T1_QC')
ann=pd.read_csv(o/'annotation.csv')[['cluster','n','NC','Lu177','evidence','top']]
ann['analysis_set']=np.select([ann.cluster.isin([1,2,3,7]),ann.cluster.isin([0,6])],['Core','Additional'],'Other')
export(ann,'T2_clusters')
marks='Krt8 Krt18 Rhox5 Sox9 Dpt Col3a1 Dcn Pdgfra Ptprc Cd3d C1qa Pecam1 Mki67 Top2a'.split()
jj=f.get_indexer(marks)
assert min(jj)>=0
mks=[]
for c,a in m.groupby('cl'):
    b=x[m.index.get_indexer(a.index)][:,jj]
    for gene,p,avg in zip(marks,b.getnnz(0)/len(a),b.mean(0).A1):mks.append(dict(cluster=c,gene=gene,detected_pct=100*p,mean_log=avg))
mk=pd.DataFrame(mks)
mk['relative']=mk.mean_log/mk.groupby('gene').mean_log.transform('max')
export(mk,'S2_markers')
u['bin']=pd.qcut(u.umi,5,labels=False)
u['cy']=pd.qcut(u.Cycle.rank(method='average'),5,duplicates='drop',labels=False)
u['dual_pct']=100*u.both
mods=['RS','SSBR','BER','HR','NHEJ','DDR']
genes=sum([sets[k].split() for k in mods],[])
metrics=mods+['dual_pct']+genes
old=pd.read_csv(o/'round2/repair_matched.csv')
rows=[]; strata=[]
for name,mask in [('Core',core),('Expanded',u.cl>=0)]:
    y=u[mask]
    for mode,bins in [('raw',[]),('phase',['cl','phase','bin']),('cycling',['cl','cy','bin'])]:
        if mode=='raw':
            z=y.groupby('group')[metrics].mean()
            size=y.groupby('group').size()
        else:
            t=y.groupby(bins+['group'],observed=True)
            w=t.size().unstack().fillna(0)
            w['weight']=w.min(axis=1).where(w.min(axis=1)>=5,0)
            strata.append(w.reset_index().assign(scope=name,mode=mode))
            w=w.weight
            z=t[metrics].mean().unstack().mul(w,axis=0).sum().unstack(0)/w.sum()
            size=dict.fromkeys(groups,w.sum())
        match=old[(old.scope==name)&(old.strata==('+'.join(bins) if bins else 'raw'))].set_index('group')
        np.testing.assert_allclose(z.loc[groups,mods],match.loc[groups,mods],atol=1e-7)
        np.testing.assert_allclose(z.loc[groups,'dual_pct'],100*match.loc[groups,'both'],atol=1e-7)
        for k in metrics:
            nc,lu=z.loc[groups,k]
            rows.append(dict(scope=name,mode=mode,metric=k,NC=nc,Lu177=lu,delta=lu-nc,NC_n_or_weight=size['control'],Lu_n_or_weight=size['Lu177']))
r=pd.DataFrame(rows)
export(r[r.metric.isin(mods+['dual_pct'])],'T3_scores')
export(r[r.metric.isin(genes)],'T4_genes')
export(pd.concat(strata),'S3_weights')
rr=pd.read_csv(o/'repair.csv')
export(rr[rr['set'].isin(['core','expanded'])][['q','set','group','n','both_n','both_pct','cycle_n','high_in_cycle']],'T5_dual')
out=[]
for module in ['RS','SSBR']:
    for (scope,mode),a in r[r.metric.isin(sets[module].split())].groupby(['scope','mode']):
        for row in a.itertuples():
            out.append(dict(module=module,scope=scope,mode=mode,omitted=row.metric,
                delta_without_gene=(a.delta.sum()-row.delta)/(len(a)-1),
                net_contribution_pct=100*row.delta/a.delta.sum(),positive_genes=sum(a.delta>0),total_genes=len(a)))
loo=pd.DataFrame(out)
export(loo,'S4_leave_one_out')
print(loo[loo.omitted.isin(['Tipin','Parp1'])].round(6).to_string(index=False))
def deliver(fig,name):
    for ext in ['png','pdf']:
        path=figures/(name+'.'+ext)
        fig.savefig(path,bbox_inches='tight',dpi=350,pad_inches=.14)
        if ext=='pdf':
            with fitz.open(path) as doc:
                assert all(doc[0].rect.contains(fitz.Rect(*w[:4])) for w in doc[0].get_text('words'))
        else:
            with Image.open(path) as im:
                assert min(im.info['dpi'])>=349
                im.verify()
    plt.close(fig)
def heading(ax,text):
    ax.set_title(text,loc='left',fontsize=17,weight='bold')
fig=plt.figure(figsize=(13,10.5),layout='constrained')
grid=fig.add_gridspec(2,2,height_ratios=[1,1.15])
for i,(g,label) in enumerate(zip(groups,names)):
    ax=fig.add_subplot(grid[0,i])
    t=m[m.group==g].sample(frac=1,random_state=177)
    col=t.cl.map(ann.set_index('cluster').analysis_set).map({'Core':NPG[3],'Additional':NPG[5],'Other':'#D2DADF'})
    ax.scatter(t.u,t.v,c=col,s=3,linewidths=0,rasterized=True)
    for c in [0,1,2,3,6,7]:
        p=m[m.cl==c]
        mid=p[['u','v']].median()
        w=p.loc[((p[['u','v']]-mid)**2).sum(axis=1).idxmin()]
        ax.text(w.u,w.v,str(c),ha='center',va='center',weight='bold',fontsize=13,bbox=dict(boxstyle='circle,pad=.12',fc='white',ec='none',alpha=.9))
    ax.set(xlim=(m.u.min()-1,m.u.max()+1),ylim=(m.v.min()-1,m.v.max()+1),xlabel='UMAP 1',ylabel='UMAP 2',xticks=[],yticks=[])
    heading(ax,'AB'[i]+'   '+label+f'   (n = {len(t):,})')
    ax.legend([Line2D([],[],ls='',marker='o',ms=10,c=c) for c in [NPG[3],NPG[5],'#D2DADF']],['Core','C0 and C6','Other'],loc='upper center',bbox_to_anchor=(.5,-.08),ncol=3)
ax=fig.add_subplot(grid[1,:])
cs=[1,2,3,7,0,6,10,4,5,11]
q=mk[mk.cluster.isin(cs)]
dots=ax.scatter([marks.index(g) for g in q.gene],[cs.index(c) for c in q.cluster],c=q.relative,cmap=seq,vmin=0,vmax=1,s=q.detected_pct*4,edgecolor='#8A9DAF',linewidth=.35)
ax.set(xticks=range(len(marks)),xticklabels=marks,yticks=range(len(cs)),yticklabels=['C'+str(c) for c in cs],ylim=(9.6,-.6))
ax.tick_params(axis='x',rotation=45)
for h in [3.5,5.5]:ax.axhline(h,lw=.9,color='#99AABB',ls='--')
heading(ax,'C   Lineage and cycling markers')
fig.colorbar(dots,ax=ax,shrink=.83,label='Relative mean expression')
ax.legend([ax.scatter([],[],s=p*4,c='#8393A7') for p in [10,50,100]],['10%','50%','100%'],ncol=3,title='Cells with detectable RNA',loc='upper center',bbox_to_anchor=(.5,-.18))
deliver(fig,'01_candidate_cells')
fig=plt.figure(figsize=(14,11),layout='constrained')
grid=fig.add_gridspec(2,2,height_ratios=[1,1.15])
main=r[(r.scope=='Core')&(r['mode']=='phase')].set_index('metric')
def paired(ax,v,labels,title,unit):
    yy=np.arange(len(v))
    for i,k in enumerate(['NC','Lu177']):
        ax.barh(yy+.35*(i-.5),v[k],.33,color=colors[i],label=names[i])
    ax.set(yticks=yy,yticklabels=labels,xlabel=unit)
    ax.invert_yaxis()
    heading(ax,title)
    ax.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.16))
paired(fig.add_subplot(grid[0,0]),main.loc[mods],mods,'A   Repair-related modules','Weighted mean score')
paired(fig.add_subplot(grid[0,1]),main.loc[sets['SSBR'].split()],sets['SSBR'].split(),'B   Single-strand break repair','Weighted mean log expression')
ax=fig.add_subplot(grid[1,0])
v=main.loc[sets['RS'].split()].delta.sort_values()
ax.barh(v.index,v,color=[NPG[2] if k=='Tipin' else NPG[3] for k in v.index])
ax.axvline(0,c='#465566',lw=1)
ax.set_xlabel('Mean log expression (Lu-177 minus NC)')
heading(ax,'C   Replication-associated genes')
a=r[r.metric=='dual_pct']
paired(fig.add_subplot(grid[1,1]),a,['Core, raw','Core, phase','Core, cycling','Expanded, raw','Expanded, phase','Expanded, cycling'],'D   High cycling and SSBR','Double-high cells (%)')
deliver(fig,'02_replication_repair')
