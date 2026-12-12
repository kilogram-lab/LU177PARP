from lineage import *
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import NearestNeighbors
import igraph as ig,leidenalg as la
from sklearn.metrics import adjusted_rand_score
t=m[m.state.isin(['N0','N1'])].copy()
y=x[t.index]
mu=y.mean(0).A1
score=(y.power(2).mean(0).A1-mu**2)/(mu+.05)
score[(y.getnnz(0)<10)|f.str.match('^mt-|^Rp[sl][0-9]|^Hb[ab]-')|f.isin(['Ccl3','Ccl4','Lcn2','Cstb'])]=0
h=np.where(score>0)[0]
h=h[np.argsort(-score[h])[:1000]]
p=PCA(20,random_state=177,svd_solver='randomized').fit_transform(StandardScaler().fit_transform(y[:,h].toarray()).clip(-10,10))
ans=[]
for neighbors in [15,30]:
    kn=NearestNeighbors(n_neighbors=neighbors).fit(p).kneighbors_graph()
    G=ig.Graph(n=len(p),edges=np.column_stack(sp.triu(kn.maximum(kn.T),1).nonzero()))
    for res in [.3,.5,.8]:
        c=np.array(la.find_partition(G,la.RBConfigurationVertexPartition,resolution_parameter=res,seed=177).membership)
        for k in np.unique(c):
            mask=c==k
            yt=t[mask]
            top=f[h[np.argsort(-(y[mask].mean(0).A1-mu)[h])[:10]]]
            ans.append(dict(k=neighbors,res=res,ARI=adjusted_rand_score(t.state,c),cluster=k,n=len(yt),NC=sum(yt.group=='control'),Lu=sum(yt.group=='Lu177'),N0=sum(yt.state=='N0'),top=' '.join(top)))
r=pd.DataFrame(ans)
print(r.round(2).to_string(index=False))
r.to_csv(d/'blind.csv',index=False)
# Chromosome-order negative control, maintaining genes and group labels.
v=pd.read_csv(d/'gene_positions.csv',index_col=0)
idx=f.get_indexer(v.index)
r=[]
for g in groups:
    b=pd.Index(pd.read_csv(o/(g+'.csv')).barcode)
    raw=sp.load_npz(o/(g+'.npz')).T.tocsr()
    for cl in [[1,2,3,7],[0],[6],[10],[11],[4],[5]]:
        sub=m[(m.group==g)&m.cl.isin(cl)]
        sums=raw[b.get_indexer(sub.barcode)].sum(0).A1
        r.append(np.log2(1+1e6*sums[idx]/sums.sum()))
r=np.stack(r)
z=np.clip(r-r[[3,4,5,6,10,11,12,13]].mean(0),-2,2)
bins=pd.factorize(pd.MultiIndex.from_frame(v[['chr','bin']]))[0]
def compare(z):
    a=np.stack([np.bincount(bins[::2],weights=row[::2])/np.bincount(bins[::2]) for row in z])
    b=np.stack([np.bincount(bins[1::2],weights=row[1::2])/np.bincount(bins[1::2]) for row in z])
    return [np.corrcoef(a[i],b[j])[0,1] for i,j in [(0,8),(0,9),(7,1),(7,2)]]
rng=np.random.default_rng(177)
q=pd.DataFrame([compare(z)]+[compare(z[:,rng.permutation(len(v))]) for _ in range(100)],columns=['Lu0','Lu6','NC0','NC6'])
q.to_csv(d/'shuffle.csv',index=False)
print(q.iloc[0],q.iloc[1:].quantile(.95))
