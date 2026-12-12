import os
os.environ['OPENBLAS_NUM_THREADS']='5'
from plots import *
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import NearestNeighbors
import igraph as ig,leidenalg as la
m=pd.read_csv(o/'map.csv')
x=sp.load_npz(o/'log.npz')
f=pd.read_csv(o/'genes.csv')
for label,sel in [('T',m.cl.isin([4,8,12])),('TAN',m.cl==9),('Tumor',m.cl.isin([1,2,3,7]))]:
    t=m[sel].copy()
    y=x[t.index]
    mu=y.mean(0).A1
    score=(y.power(2).mean(0).A1-mu**2)/(mu+.05)
    score[(y.getnnz(0)<10)|f.gene.str.match('^mt-|^Rp[sl][0-9]|^Hb[ab]-')]=0
    h=np.argsort(-score)[:1500]
    pc=PCA(20,random_state=177,svd_solver='randomized').fit_transform(StandardScaler().fit_transform(y[:,h].toarray()).clip(-10,10))
    kn=NearestNeighbors(n_neighbors=15).fit(pc).kneighbors_graph()
    G=ig.Graph(n=len(pc),edges=np.column_stack(sp.triu(kn.maximum(kn.T),1).nonzero()))
    t['sub']=la.find_partition(G,la.RBConfigurationVertexPartition,resolution_parameter=.5,seed=177).membership
    t[['cell','group','cl','sub']].to_csv(o/(label+'_sub.csv'),index=False)
    for k,a in t.groupby('sub'):
        top=f.gene[np.argsort(mu-x[a.index].mean(0).A1)[:15]]
        print(label,k,len(a),sum(a.group=='Lu177'),' '.join(top))
