from plots import *
import gzip
for g in groups:
    d=o.parent/'01data'/g/g/'3.Seurat'
    s=d/'Summary_files'
    print(pd.read_table(s/'sample.info.xls'))
    t=pd.read_table(s/'Cell.xls',index_col=0)
    m=pd.read_csv(o/(g+'.csv'),index_col=0)
    assert t.index.is_unique and set(t.index)==set(m.dropna(subset=['vendor']).index)
    z=m.loc[t.index]
    print(t.Sample.unique(),(t.UMI-z.umi).value_counts().head(),(t.Gene_Number-z.genes).value_counts().head(),(t.Cluster!=z.vendor).sum())
    print('Cell metadata mapped',g,len(t),'QC pass without vendor label',m.loc[(m.mt<=10)&(m.genes>=300)&(m.df=='Singlet'),'label'].isna().sum())
    genes=pd.read_table(d/'1.Expression/doubletfinder_filtered_matrix/features.tsv.gz',header=None)[1]
    x=sp.load_npz(o/(g+'.npz')).tocsr()
    with gzip.open(s/'all.normalized.xls.gz','rt') as fh:
        b=fh.readline().strip().split()
        assert set(b)==set(t.index) and len(b)==len(t)
        x=x[:,m.index.get_indexer(b)]
        scale=1e6/t.loc[b,"UMI"].values
        lookup=dict(zip(genes,range(len(genes))))
        errors=0
        maximum=0
        seen=set()
        for line in fh:
            gene,vals=line.split('\t',1)
            a=np.fromstring(vals,sep='\t')
            assert gene not in seen and len(a)==len(b)
            seen.add(gene)
            delta=abs(a-x[lookup[gene]].toarray()[0]*scale)
            maximum=max(maximum,delta.max())
            errors+=np.count_nonzero(delta>1e-6)
        print('normalized shape',len(seen),len(b),'max error',maximum,'differences >1e-6',errors,'omitted nonzero genes',sum(genes[x.getnnz(1)>0].isin(set(genes)-seen)))
