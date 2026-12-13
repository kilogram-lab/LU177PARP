"""Paired transcript scores in S1 with conditional independence benchmarks."""
from plots import o,groups,sp,pd,np
d=o/'tumor_v1'
out=d/'figure12_13'
out.mkdir(exist_ok=True)
m=pd.read_csv(d/'figure09'/'cells.csv',index_col='cell').query("state=='S1'").copy()
v=pd.read_csv(o/'cells_final_v1.csv',index_col='cell').loc[m.index]
assert m.index.is_unique and v.cell_type.eq('Tumor cells').all() and m.group.value_counts()[groups].tolist()==[2082,2753]
pd.testing.assert_frame_equal(m[['group','umi','cl']],v[['group','umi','cl']])
repair='Parp1 Parp2 Xrcc1 Lig3 Pnkp Aptx Tdp1'.split()
stress='Atr Atrip Chek1 Clspn Rpa1 Rpa2 Rpa3 Timeless Tipin Hus1 Rad17'.split()
assert not set(repair)&set(stress)
genes=repair+stress
idx=pd.Index(pd.read_csv(o/'genes.csv').gene).get_indexer(genes)
assert idx.min()>=0
ref=pd.read_csv(d/'figure10_11'/'10_S1.csv',index_col=0)
for g in groups:
    ids=m.index[m.group==g]
    ix=pd.Index(g+'_'+pd.read_csv(o/(g+'.csv')).barcode)
    assert ix.is_unique and ids.isin(ix).all()
    x=sp.load_npz(o/(g+'.npz')).T.tocsr()[ix.get_indexer(ids)]
    assert np.array_equal(x.sum(1).A1,m.loc[ids,'umi'])
    y=x[:,idx].toarray()
    np.testing.assert_array_equal(y.sum(0),ref.loc[genes,g])
    m.loc[ids,genes]=y
m['bin']=pd.qcut(m.umi,5,labels=False)
z=np.log1p(m[genes].div(m.umi,axis=0)*1e4)
m['R']=z[repair].mean(axis=1)
m['T']=z[stress].mean(axis=1)
m['P']=m.Parp1+m.Parp2>0
m['extra']=m[repair[2:]].sum(axis=1)>0
m['hits']=(m[stress]>0).sum(axis=1)
summary=[]
strata=[]
def compare(key,r,t,cutr=None,cutt=None):
    w=m[['phase','bin','group']].assign(r=r,t=t,b=r&t)
    counts=pd.crosstab([w.phase,w.bin],w.group)
    weights=counts.min(axis=1)
    for g in groups:
        a=w[w.group==g]
        s=a.groupby(['phase','bin'])[['r','t','b']].mean()
        s['expected']=s.r*s.t
        s['weight']=weights
        strata.append(s.assign(metric=key,group=g).reset_index())
        wt=s.weight/s.weight.sum()
        obs=(s.b*wt).sum()
        exp=(s.expected*wt).sum()
        summary.append(dict(metric=key,group=g,n=len(a),cutR=cutr,cutT=cutt,R_pct=a.r.mean()*100,T_pct=a.t.mean()*100,
            both=a.b.sum(),pct=a.b.mean()*100,expected=100*a.r.mean()*a.t.mean(),balanced=100*obs,conditional=100*exp,excess_pp=100*(obs-exp)))
def high(x,q):
    c=x[m.group=='control'].quantile(q)
    return x>c,c
for q in [.65,.70,.75,.80,.85,.90]:
    r,cr=high(m.R,q)
    t,ct=high(m['T'],q)
    compare('Q'+str(round(q*100)),r,t,cr,ct)
    if q==.75:
        m['rh'],m['th']=r,t
        m['joint']=r&t
compare('Parp1+RS1',m.Parp1>0,m.hits>=1)
compare('Parp12+RS2',m.P,m.hits>=2)
compare('strict',m.P&m.extra,m.hits>=2)
compare('Q75 + Parp',m.rh&m.P,m.th)
for drop in [*genes,'both_Parp']:
    remove=['Parp1','Parp2'] if drop=='both_Parp' else [drop]
    r,cr=high(z[[g for g in repair if g not in remove]].mean(axis=1),.75)
    t,ct=high(z[[g for g in stress if g not in remove]].mean(axis=1),.75)
    compare('omit '+drop,r,t,cr,ct)
s=pd.DataFrame(summary)
s.to_csv(out/'13_checks.csv',index=False)
pd.concat(strata).to_csv(out/'13_strata.csv',index=False)
m.to_csv(out/'12_cells.csv')
rows=[]
for (g,k),a in m.groupby(['group','phase']):
    rows.append([g,k,len(a),a.joint.sum(),100*a.joint.mean()])
pd.DataFrame(rows,columns=['group','phase','n','both','pct']).to_csv(out/'12_phase.csv',index=False)
for g in groups:
    a=m[m.group==g]
    print(g,a[['R','T']].corr(method='spearman').iloc[0,1],a.loc[a.joint,'P'].mean(),a.loc[a.joint,'extra'].mean())
print(s.head(20).round(4).to_string(index=False))
print(rows)
print(s.tail(2).to_string(index=False))
