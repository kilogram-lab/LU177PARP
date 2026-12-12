from pathlib import Path
import numpy as np, pandas as pd, scipy.io as io, scipy.sparse as sp
root=Path(__file__).resolve().parents[1]
out=root/'03result'
def read(d):
    f=pd.read_csv(d/'features.tsv.gz',sep='\t',header=None)
    b=pd.read_csv(d/'barcodes.tsv.gz',header=None)[0]
    x=io.mmread(d/'matrix.mtx.gz')
    print(d.name,x.shape,x.nnz,'duplicate symbols',f[1].duplicated().sum())
    assert x.shape==(len(f),len(b)) and not f.isna().any().any() and not b.isna().any()
    assert f[0].is_unique and b.is_unique and x.dtype.kind=='i' and x.data.min()>0
    y=x.tocsc()
    assert y.nnz==x.nnz
    return f,b,y
old=set()
for g in ['control','Lu177']:
    d=root/'01data'/g/g
    a=d/'2.Basic_analysis'
    e=d/'3.Seurat'/'1.Expression'
    print(g)
    f,b,x=read(a/'2.2.filtered_feature_bc_matrix')
    print('shared barcodes',len(old.intersection(b)))
    old.update(b)
    if g=='control': ref=f
    assert f.equals(ref)
    m=pd.read_csv(a/'summary_cell.pca_umap_clustering.csv',index_col=0)
    assert set(m.index)==set(b) and m.index.is_unique
    m=m.loc[b].copy()
    m['umi']=x.sum(0).A1
    m['genes']=np.diff(x.indptr)
    m['mt']=100*x[f[1].str.startswith('mt-').values].sum(0).A1/m.umi
    print(m[['umi','genes','mt']].quantile([0,.01,.05,.5,.95,.99,1]))
    print('metadata mismatches',sum(m.umi!=m.nUMI),sum(m.genes!=m.nGene),max(abs(m.mt-m['percent.mito'])))
    t=pd.read_csv(e/'Doublets_predict_info.csv',index_col=0)
    print(t['DF.classifications'].value_counts(),len(b)-len(t),len(t.index.difference(b)))
    m['df']=t['DF.classifications']
    c=pd.read_csv(d/'3.Seurat/3.Cluster_and_diff/seurat_cluster.csv',index_col=0)
    v=pd.read_table(d/'6.CellTypeAnno/celltype_prediction.txt').set_index('cluster')
    m['vendor']=c.Cluster
    m['label']=m.vendor.map(v.celltype)
    print('vendor',len(c),m.label.count(),c.index.duplicated().sum())
    m['group']=g
    m.to_csv(out/(g+'.csv'),index_label='barcode')
    r,h,z=read(a/'2.1.raw_feature_bc_matrix')
    assert r.equals(f) and set(b)<=set(h)
    raw=z[:,pd.Index(h).get_indexer(b)]
    del z
    print('raw differences',(raw!=x).nnz)
    assert (raw!=x).nnz==0
    sp.save_npz(out/(g+'.npz'),raw,compressed=False)
    f.to_csv(out/'features.csv',index=False)
    r,h,z=read(e/'doubletfinder_filtered_matrix')
    print('DF differences',sum(r[0]!=f[0]),sum(r[1]!=f[1]),len(set(h)^set(c.index)),len(set(h)^set(m.index[m.df=='Singlet'])),(x[:,pd.Index(b).get_indexer(h)]!=z).nnz)
    del x,z,raw
