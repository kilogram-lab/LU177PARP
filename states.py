from plots import *
m=pd.read_csv(o/'cells.csv')
x=sp.load_npz(o/'log.npz')
f=pd.Index(pd.read_csv(o/'genes.csv').gene)
genes='Ccl3 Ccl4 Lcn2 Csf3r S100a8 S100a9 Ly6g Retnlg Mmp8 Cxcr2 Il1b Cxcl2 Cd274 Lyz2 C1qa Adgre1 Ccr2 Krt8'.split()
j=f.get_indexer(genes)
assert min(j)>=0
rows=[]
for (g,k),t in m.groupby(['group','TAN']):
    y=x[t.index][:,j]
    for gene,p,v in zip(genes,y.getnnz(0)/len(t),y.mean(0).A1):
        rows.append(dict(group=g,state=k,n=len(t),gene=gene,detected=p,mean_log=v))
d=pd.DataFrame(rows)
d.to_csv(o/'TAN_states.csv',index=False)
a=d[d.state!=2].pivot(index='gene',columns=['group','state'],values='detected')
print(a.round(3))
fig,(left,right)=plt.subplots(1,2,figsize=(15,6),gridspec_kw={'width_ratios':[1,2]},layout='constrained')
for i,g in enumerate(groups):
    t=m[(m.group==g)&m.TAN.isin([0,1])]
    p=100*(t.TAN==0).mean()
    left.bar(i,p,color=colors[i],width=.6)
    left.text(i,p+2,f'{p:.1f}%\n{sum(t.TAN==0)} / {len(t)}',ha='center')
left.set(xticks=[0,1],xticklabels=names,ylim=(0,100),ylabel='Share of neutrophil-like cells (%)',title='Ccl3 / Lcn2-rich state')
z=a.loc[genes[:12],[(g,k) for k in [0,1] for g in groups]].T
im=right.imshow(z,cmap='Blues',vmin=0,vmax=1,aspect='auto')
right.set(yticks=range(4),yticklabels=['State '+str(k)+' | '+name for k in [0,1] for name in names],xticks=range(12),xticklabels=z.columns,title='Fraction of cells with detectable RNA')
right.tick_params(axis='x',rotation=60)
fig.colorbar(im,ax=right,shrink=.7)
save(fig,'10_states')
c=pd.read_csv(o/'composition.csv')
assert np.allclose(c.groupby('group').percent.sum(),100)
assert c.n.sum()==len(m) and m.cell.is_unique
for i in range(1,11):
    for ext in ['pdf','png']:
        files=list(o.glob(f'{i:02}_*.{ext}'))
        assert len(files)==1 and files[0].stat().st_size>1000
