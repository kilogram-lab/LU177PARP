from plots import o, pd, sp
m=pd.read_csv(o/'cells.csv')
f=pd.Index(pd.read_csv(o/'genes.csv').gene)
genes='Acta1 Myl1 Mylpf Tnnt3 Ckm Myh11 Acta2 Tagln Cnn1 Cd3d Trac Cd8b1 Nkg7 Cd79a Ms4a1 Cd19 Csf3r S100a8 S100a9 Cxcr2 Krt8 Krt18 Rhox5'.split()
j=f.get_indexer(genes)
assert min(j)>=0
y=pd.DataFrame(sp.load_npz(o/'log.npz')[:,j].toarray()>0,columns=genes)
y['T_and_Krt8']=(y.Trac|y.Cd3d)&y.Krt8
y['gran_and_Krt8']=(y.S100a8|y.S100a9|y.Csf3r)&y.Krt8
y['B_any']=y.Cd79a|y.Ms4a1|y.Cd19
a=y.groupby(m.type).sum()
a.insert(0,'median_UMI',m.groupby('type').umi.median())
a.insert(0,'n',m.type.value_counts())
a.to_csv(o/'05_marker_counts.csv')
print(a.loc[['Skeletal muscle','T / NK','Mixed lymphoid','Neutrophil-like','Mixed granulocyte']].to_string())
