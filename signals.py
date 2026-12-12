from lineage import *
from scipy.stats import hypergeom
pairs=[('Ccl3','Ccr5'),('Ccl4','Ccr5'),('Ccl5','Ccr5'),('Cxcl9','Cxcr3'),('Cxcl10','Cxcr3'),('Cd274','Pdcd1'),('Tgfb1','Tgfbr2'),('Icam1','Itgal'),('Cxcl2','Cxcr2')]
genes=sorted(set(sum([list(p) for p in pairs],[])+['Lcn2','Cd8b1','Cd3d','Trac','Ifng','Gzmb','Prf1','Tcf7','Tox','Havcr2','Lag3','Cstb']))
j=f.get_indexer(genes)
assert min(j)>=0
rows=[]; rec=[]
for g in groups:
    t=m[m.group==g].copy()
    b=pd.Index(pd.read_csv(o/(g+'.csv')).barcode)
    r=sp.load_npz(o/(g+'.npz'))[j,:].T.tocsr()[b.get_indexer(t.barcode)].toarray()
    y=pd.DataFrame(r,index=t.index,columns=genes)
    for k,a in t.groupby('state'):
        v=y.loc[a.index]
        for gene in genes:
            rows.append(dict(group=g,state=k,n=len(a),gene=gene,umi=v[gene].sum(),cpm=1e6*v[gene].sum()/a.umi.sum(),fraction_of_transcripts=v[gene].sum()/max(1,y[gene].sum()),detected=(v[gene]>0).mean()))
    for k,mask in [('T0',t.state=='T0'),('T0_strict',(t.state=='T0')&(y.Cd8b1>0)&((y.Cd3d+y.Trac)>0)),('N0',t.state=='N0'),('N1',t.state=='N1')]:
        target=1200 if k.startswith('T') else 800
        a=t[mask&(t.umi>=target)]
        v=y.loc[a.index]
        z=hypergeom.sf(0,a.umi.values[:,None],v.values,target)
        for gene,p in zip(genes,z.mean(axis=0)):
            rec.append(dict(group=g,state=k,n=len(a),gene=gene,depth=target,expected=p))
s=pd.DataFrame(rows)
s.to_csv(d/'sources.csv',index=False)
a=pd.DataFrame(rec)
a.to_csv(d/'equal_depth.csv',index=False)
for gene in ['Ccl3','Ccl4','Lcn2']:
    print(gene,s[s.gene==gene].pivot(index='state',columns='group',values='fraction_of_transcripts').sort_values('Lu177',ascending=False).head(5).round(3))
z=a.pivot(index='gene',columns=['state','group'],values='expected')
print(z.loc[['Ccr5','Ccl3','Ccl4','Lcn2','Pdcd1','Ifng','Gzmb','Prf1','Tcf7','Cxcr3']].round(3).to_string())
out=[]
for l,r in pairs:
    for g in groups:
        for k in ['N0','N1','C5','T0','T1','T3']:
            def fetch(gene,key):
                return s[(s.gene==gene)&(s.state==key)&(s.group==g)].iloc[0]
            v=fetch(l,k)
            w=fetch(r,'T0')
            out.append(dict(group=g,source=k,target='T0',ligand=l,receptor=r,source_detection=v.detected,source_umi_share=v.fraction_of_transcripts,receiver_detection=w.detected))
pd.DataFrame(out).to_csv(d/'candidates.csv',index=False)
p=s[s.gene.isin(['Ccl3','Ccl4','Lcn2','Cxcl9','Cxcl10','Cd274'])].pivot(index='state',columns=['gene','group'],values='fraction_of_transcripts')
p=p.reindex(columns=[(l,g) for l in ['Ccl3','Ccl4','Lcn2','Cxcl9','Cxcl10','Cd274'] for g in groups])
p=p.loc[p.max(axis=1)>.04]
p.loc['Remaining']=1-p.sum()
p.columns=[l+' '+('NC' if g=='control' else 'Lu') for l,g in p.columns]
plot(p*100,'Share of captured gene UMIs across all cells (%)','14_sources')
# Symmetric allocation of N0/N1 detection difference to mixture and within-state components.
w=pd.crosstab(m.group,m.state)[['N0','N1']]
w=w.div(w.sum(axis=1),axis=0)
ans=[]
for gene in ['Ccl3','Ccl4','Lcn2','Cd274','Cstb']:
    p=s[s.gene==gene].pivot(index='group',columns='state',values='detected')[['N0','N1']]
    mix=((w.loc['Lu177']-w.loc['control'])*p.mean()).sum()
    within=((p.loc['Lu177']-p.loc['control'])*w.mean()).sum()
    ans.append(dict(gene=gene,total=mix+within,mix=mix,within=within))
print(pd.DataFrame(ans).round(3))
pd.DataFrame(ans).to_csv(d/'decomposition.csv',index=False)
