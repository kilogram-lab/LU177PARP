import os
os.environ.update(OPENBLAS_NUM_THREADS='5',NUMBA_NUM_THREADS='5',MKL_NUM_THREADS='5')
from pathlib import Path
import pandas as pd,numpy as np,scipy.sparse as sp,igraph as ig,leidenalg as la
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import NearestNeighbors
from umap import UMAP
from importlib.metadata import version
import sys
o=Path(__file__).resolve().parents[1]/'03result'
seed=177
print(sys.version)
for pkg in 'numpy pandas scipy matplotlib scikit-learn umap-learn igraph leidenalg numba'.split():
    print(pkg,version(pkg))
groups=['control','Lu177']
m=pd.concat([pd.read_csv(o/(g+'.csv')) for g in groups],ignore_index=True)
m.index=m.group+'_'+m.barcode
assert m.index.is_unique
m['keep']=(m.genes>=300)&(m.umi>=500)&(m.mt<=10)&(m.df=='Singlet')
m.to_csv(o/'qc.csv',index_label='cell')
for g,t in m.groupby('group'):
    print(g,len(t),t.keep.sum(),t.loc[t.keep,['genes','umi','mt']].median())
x=sp.vstack([sp.load_npz(o/(g+'.npz')).T for g in groups],format='csr')[m.keep.values].astype('f')
m=m[m.keep].copy()
f=pd.read_csv(o/'features.csv')
f['gene']=f['1'].mask(f['1'].duplicated(),f['0'])
x=x.multiply((10000/m.umi.to_numpy(dtype='f'))[:,None]).tocsr()
x.data=np.log1p(x.data)
sp.save_npz(o/'log.npz',x,compressed=False)
mu=x.mean(0).A1
disp=np.log(np.maximum(x.power(2).mean(0).A1-mu**2,1e-9)/np.maximum(mu,1e-9))
valid=(x.getnnz(0)>=30)&~f.gene.str.match('^mt-|^Rp[sl][0-9]|^Hb[ab]-')
a=pd.DataFrame(dict(mu=mu,disp=disp))[valid]
z=a.groupby(pd.qcut(a.mu,20,duplicates='drop'),observed=True).disp.transform(lambda t:(t-t.mean())/t.std())
h=z.nlargest(2500).index
f['hvg']=f.index.isin(h)
f.to_csv(o/'genes.csv',index=False)
X=StandardScaler().fit_transform(x[:,h].toarray()).clip(-10,10)
p=PCA(50,svd_solver='randomized',random_state=seed)
pc=p.fit_transform(X)
np.save(o/'pcs.npy',pc)
pd.DataFrame(p.components_.T,index=f.gene[h]).to_csv(o/'loadings.csv')
np.savetxt(o/'variance.txt',p.explained_variance_ratio_)
print('PCA',p.explained_variance_ratio_[::5])
del X
def graph(pc):
    kn=NearestNeighbors(n_neighbors=20).fit(pc).kneighbors_graph()
    return ig.Graph(n=len(pc),edges=np.column_stack(sp.triu(kn.maximum(kn.T),1).nonzero()))
def partition(G,res):
    return la.find_partition(G,la.RBConfigurationVertexPartition,resolution_parameter=res,seed=seed).membership
G=graph(pc[:,:30])
for r in [.35,.6,1.]:
    m[str(r)]=partition(G,r)
m['cl']=m['0.6']
m.to_csv(o/'pre.csv')
print('clusters',m.cl.value_counts())
for c,t in m.groupby('cl'):
    y=x[m.cl.values==c]
    diff=y.mean(0).A1-mu
    print(c,len(t),sum(t.group=='Lu177'),' '.join(f.gene[np.argsort(-diff)[:12]]))
u=UMAP(n_neighbors=20,min_dist=.35,random_state=seed,n_jobs=1).fit_transform(pc[:,:30])
m[['u','v']]=u
m.to_csv(o/'map.csv',index_label='cell')
print('done')
