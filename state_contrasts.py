"""Figures 09-10: descriptive within-state contrasts using the frozen Figure 07 labels."""
from plots import o, sp, groups, pd, np
import hashlib

d = o/'tumor_v1'
out = d/'by_state'
out.mkdir(exist_ok=True)
states = ['All']+['S'+str(i) for i in range(7)]
m = pd.read_csv(d/'07_cells.csv',index_col='cell')
v = pd.read_csv(o/'cells_final_v1.csv',index_col='cell')
v = v[v.cell_type=='Tumor cells']
assert v.index.is_unique and len(v)==len(m)==23075
pd.testing.assert_frame_equal(v[['group','umi','cl']],m[['group','umi','cl']])
ref = pd.read_csv(d/'08_composition.csv',index_col=0)
pd.testing.assert_frame_equal(pd.crosstab(m.state,m.group)[groups],ref[groups],check_names=False)
f = pd.Index(pd.read_csv(o/'genes.csv').gene)
old = pd.read_csv(d/'09_genes.csv',index_col=0)
blocks = []
for g in groups:
    meta = pd.read_csv(o/(g+'.csv'))
    ix = pd.Index(g+'_'+meta.barcode)
    order = ix.get_indexer(m.index[m.group==g])
    assert ix.is_unique and min(order)>=0
    blocks.append(sp.load_npz(o/(g+'.npz')).T.tocsr()[order])
raw = sp.vstack(blocks,format='csr')
assert m.group.tolist()==sorted(m.group,key=groups.index)
assert np.array_equal(raw.sum(1).A1,m.umi)
assert f.is_unique and raw.shape==(len(m),len(f))
# Disjoint S and G2/M proxies from the original exploratory analysis.
for label,genes in [('S','Mcm3 Mcm4 Mcm6 Mcm7 Fen1 Rrm1 Gins2 Uhrf1 Cdc6 Cdc45 Pold3 Prim1'),
                    ('G2M','Nusap1 Tpx2 Ndc80 Cks1b Cks2 Smc4 Cdc20 Ttk Bub1 Kif11 Anln Hmmr')]:
    j = f.get_indexer(genes.split())
    assert min(j)>=0
    m[label] = np.log1p(raw[:,j].toarray()*1e4/m.umi.values[:,None]).mean(1)
cut = m.loc[m.group=='control',['S','G2M']].quantile(.67)
m['phase'] = np.select([(m.S>cut.S)&(m.S>m.G2M),m.G2M>cut.G2M],['S','G2M'],'other')
def cpm(x):
    return 1e6*x/x.sum()
def fold(a,b):
    return np.log2((b+1)/(a+1))

rows,weights = [],[]
for k in states:
    sub = m.copy() if k=='All' else m[m.state==k].copy()
    a = pd.DataFrame(index=f)
    for g in groups:
        cells = sub[sub.group==g]
        x = raw[m.index.get_indexer(cells.index)]
        b = x.sum(0).A1.astype(float)
        a[g] = b
        a[g+'_cpm'] = cpm(b)
        a[g+'_det_pct'] = x.getnnz(0)*100/len(cells)
        rows.append([k,g,len(cells),b.sum(),cells.umi.median(),cells.genes.median()])
    a['logFC'] = fold(a.control_cpm,a.Lu177_cpm)
    np.testing.assert_allclose(a.logFC,old.loc[f,'logFC' if k=='All' else k],atol=1e-8)
    a['eligible'] = a.control+a.Lu177>=30
    pair = np.zeros((2,len(f)))
    sub['bin'] = pd.qcut(sub.umi,5,labels=False)
    total = 0
    for (s,phase,q),t in sub.groupby(['state','phase','bin']):
        w = t.group.value_counts().reindex(groups,fill_value=0).min()
        weights.append([k,s,phase,q,w])
        if w:
            total += w
            for i,g in enumerate(groups):
                pair[i] += w*cpm(raw[m.index.get_indexer(t.index[t.group==g])].sum(0).A1.astype(float))
    a['balanced'] = fold(*(pair/total))
    a.to_csv(out/('09_'+k+'.csv'))
    print(k,a.eligible.sum(),total)
pd.DataFrame(rows,columns=['contrast','group','cells','UMI','median_umi','median_genes']).to_csv(out/'09_counts.csv',index=False)
pd.DataFrame(weights,columns=['contrast','state','phase','bin','weight']).to_csv(out/'09_weights.csv',index=False)

# Check whether S3 signals persist in its dominant parent. No identity reassignment.
pd.crosstab([m.state,m.group],m.cl).to_csv(out/'parent_counts.csv')
z = pd.DataFrame(index=f)
for g in groups:
    sub = m[(m.state=='S3') & (m.group==g) & (m.cl==6)]
    z[g] = raw[m.index.get_indexer(sub.index)].sum(0).A1.astype(float)
    z[g+'_cpm'] = cpm(z[g])
z['logFC'] = fold(z.control_cpm,z.Lu177_cpm)
z['eligible'] = z.control+z.Lu177>=30
z.to_csv(out/'S3_C6_check.csv')
