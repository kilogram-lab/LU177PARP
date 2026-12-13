"""Competitive reference for S1 raw ranks only, never a condition test."""
from plots import o,pd,np
from scipy.stats import false_discovery_control
d=o/'tumor_v1'/'figure10_11'
out=d.parent/'figure12_13'
out.mkdir(exist_ok=True)
a=pd.read_csv(d/'10_S1.csv').query('eligible').sort_values('logFC',ascending=False,kind='stable')
t=pd.read_csv(d/'11_GSEA.csv').query("state=='S1' and db!='Panel'").dropna(subset=['logFC'])[['db','pathway','used','logFC']].copy()
curves=pd.read_csv(d/'11_S1_curves.csv')
for (key,mode),v in curves.groupby(['pathway','mode']):
    assert np.isclose(v.running.iloc[np.argmax(abs(v.running.values))],pd.read_csv(d/'11_GSEA.csv',usecols=['state','pathway',mode]).query("state=='S1' and pathway==@key")[mode].item())
rng=np.random.default_rng(177)
n=len(a)
draws=np.array([rng.choice(n,int(t.used.max()),replace=False) for _ in range(5000)])
scores=abs(a.logFC.values)
for size,sub in t.groupby('used'):
    j=np.sort(draws[:,:size],axis=1)
    w=scores[j]
    run=w.cumsum(1)/w.sum(1)[:,None]
    miss=(j-np.arange(size))/(n-size)
    hi=(run-miss).max(1)
    lo=(run-w/w.sum(1)[:,None]-miss).min(1)
    es=np.where(hi>=-lo,hi,lo)
    for i,x in sub.logFC.items():
        tail=es[es*x>0]
        t.loc[i,'NES']=x/np.mean(abs(tail))
        t.loc[i,'p_gene_set']=(1+(abs(tail)>=abs(x)).sum())/(1+len(tail))
t['BH_within_db']=t.groupby('db').p_gene_set.transform(lambda s:false_discovery_control(s.to_numpy()))
t.to_csv(out/'11B_gene_set_null.csv',index=False)
v=t[t.pathway.isin(curves.pathway)]
assert len(v)==4
print(v.to_string(index=False))
v.to_csv(out/'11B_four.csv',index=False)
