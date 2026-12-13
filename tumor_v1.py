"""Joint subclustering and descriptive library contrasts for Figures 07-10."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='4', MKL_NUM_THREADS='4', NUMBA_NUM_THREADS='4')
from plots import np, pd, sp, o, groups
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
import igraph as ig
import leidenalg as la
from umap import UMAP
from importlib.metadata import version
import sys

d = o/'tumor_v1'
d.mkdir(exist_ok=True)
seed = 177
print(sys.version, {k:version(k) for k in 'numpy scipy pandas matplotlib scikit-learn umap-learn numba igraph leidenalg'.split()})
m = pd.read_csv(o/'cells_final_v1.csv', index_col='cell')
assert m.index.is_unique and m.cell_type.eq('Tumor cells').equals(m.cl.isin([0,1,2,3,6,7]))
m = m.loc[m.cell_type.eq('Tumor cells'), ['group','cl','umi','mt','genes']].copy()
f = pd.read_csv(o/'genes.csv')
assert f.gene.is_unique
xs = []
for g,n in zip(groups,[10906,12169]):
    meta = pd.read_csv(o/(g+'.csv'))
    ix = pd.Index(g+'_'+meta.barcode)
    ids = m.index[m.group==g]
    assert len(ids)==n and ix.is_unique and ids.isin(ix).all()
    x = sp.load_npz(o/(g+'.npz')).T.tocsr()[ix.get_indexer(ids)]
    assert x.shape==(n,len(f)) and np.array_equal(x.sum(1).A1,m.loc[ids,'umi'])
    assert x.data.min()>=0 and np.all(x.data==np.floor(x.data))
    xs.append(x)
assert m.group.tolist()==sorted(m.group, key=groups.index)
raw = sp.vstack(xs,format='csr')
del xs
y = raw.astype('f').multiply((10000/m.umi.to_numpy(dtype='f'))[:,None]).tocsr()
y.data = np.log1p(y.data)
mu = y.mean(0).A1
score = (y.power(2).mean(0).A1-mu**2)/(mu+.05)
score[(y.getnnz(0)<10)|f.gene.str.match('^mt-|^Rp[sl][0-9]|^Hb[ab]-')] = 0
h = np.argsort(-score)[:1500]
f.iloc[h].to_csv(d/'hvg.csv',index=False,columns=['gene'])
p = PCA(20,random_state=seed,svd_solver='randomized')
pc = p.fit_transform(StandardScaler().fit_transform(y[:,h].toarray()).clip(-10,10))
np.savetxt(d/'pca_variance.txt',p.explained_variance_ratio_)
kn = NearestNeighbors(n_neighbors=15).fit(pc).kneighbors_graph()
G = ig.Graph(n=len(pc),edges=np.column_stack(sp.triu(kn.maximum(kn.T),1).nonzero()))
m['state'] = ['S'+str(i) for i in la.find_partition(G,la.RBConfigurationVertexPartition,resolution_parameter=.5,seed=seed).membership]
tab = pd.crosstab(m.state,m.group)[groups]
print(tab)
pd.crosstab(m.state,m.cl).to_csv(d/'parent.csv')
out = tab.copy()
for g in groups:
    out[g+'_pct'] = 100*tab[g]/tab[g].sum()
out.to_csv(d/'08_composition.csv')
markers = []
for k in tab.index:
    sel = (m.state==k).values
    a = y[sel]
    avg = a.mean(0).A1
    diff = (avg-mu)/(1-sel.mean())
    det = a.getnnz(0)
    t = pd.DataFrame(dict(state=k,gene=f.gene,delta=diff,mean_log=avg,
                          pct=100*det/len(m[sel]),pct_rest=100*(y.getnnz(0)-det)/sum(~sel)))
    t = t[t.pct>=10].nlargest(100,'delta')
    markers.append(t)
    print(k,' '.join(t.gene[:12]))
pd.concat(markers).to_csv(d/'07_markers.csv',index=False)
m['depth'] = pd.qcut(m.umi,5,labels=False)
def bulk(mask):
    return raw[mask].sum(0).A1.astype(float)
def cpm(b):
    return 1e6*b/b.sum()
def ratio(a,b):
    return np.log2((b+1)/(a+1))
res = pd.DataFrame(index=f.gene)
for g in groups:
    b = bulk(m.group.eq(g).values)
    res[g] = b
    res[g+'_cpm'] = cpm(b)
res['logFC'] = ratio(res.control_cpm,res.Lu177_cpm)
res['eligible'] = (res.control+res.Lu177>=30)
for k in ['core',*tab.index]:
    mask = ~m.cl.isin([0,6]) if k=='core' else m.state.eq(k)
    if all((mask & m.group.eq(g)).sum()>=30 for g in groups):
        res[k] = ratio(*(cpm(bulk((mask & m.group.eq(g)).values)) for g in groups))
pair = np.zeros((2,len(f)))
weights = []
for (s,q),a in m.groupby(['state','depth']):
    w = a.group.value_counts().reindex(groups,fill_value=0).min()
    weights.append((s,q,w))
    if w:
        for i,g in enumerate(groups):
            pair[i] += w*cpm(bulk(m.index.isin(a.index[a.group==g])))
pd.DataFrame(weights,columns=['state','umi_bin','weight']).to_csv(d/'weights.csv',index=False)
res['matched'] = ratio(*(pair/sum(w for _,_,w in weights)))
res.sort_values('logFC',ascending=False).to_csv(d/'09_genes.csv')
print('UMAP')
m[['u','v']] = UMAP(n_neighbors=15,min_dist=.35,random_state=seed,n_jobs=1).fit_transform(pc)
m.to_csv(d/'07_cells.csv')
print('done')
