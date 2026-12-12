from plots import *
m=pd.read_csv(o/'pre.csv')
x=sp.load_npz(o/'log.npz')
f=pd.read_csv(o/'genes.csv').gene
for genes in ['Krt8 Krt18 Krt19 Itga6 Sox9 Afp Alb Gpc3 F3 Rhox5 Col3a1 Dcn Pdgfra Dpt Ptprc Cd3d Cd8b1 Mki67','Cd79a Ms4a1 Cd19 Cd8a Trac Ncr1 Csf3r Ly6g S100a8 C1qa Adgre1 Ccr2 Flt3 Itgax Pecam1']:
    y=pd.DataFrame((x[:,pd.Index(f).get_indexer(genes.split())]>0).toarray(),columns=genes.split())
    print((y.groupby(m.cl).mean()*100).round().astype(int).to_string())
print(pd.crosstab(m.cl,m['1.0']).to_string())
for c,t in m.groupby('cl'):print(c,t.label.value_counts().head(3).to_dict())
