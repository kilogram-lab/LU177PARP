"""Descriptive, non-repair screen of frozen Figure 07 states."""
from plots import o, pd, np, sp, groups
from hashlib import sha256
d = o/'tumor_v1'
out = d/'figure09'
out.mkdir(exist_ok=True)
m = pd.read_csv(d/'07_cells.csv',index_col='cell')
v = pd.read_csv(o/'cells_final_v1.csv',index_col='cell')
ref = pd.read_csv(o/'map.csv',index_col='cell')
assert m.index.is_unique and ref.index.is_unique and v.index.is_unique and len(m)==23075
for a in [v[v.cell_type=='Tumor cells'],ref.loc[m.index]]:
    pd.testing.assert_frame_equal(a[['umi','group','cl']],m[['umi','group','cl']])
tab = pd.crosstab(m.state,m.group)[groups]
pd.testing.assert_frame_equal(tab,pd.read_csv(d/'08_composition.csv',index_col=0)[groups],check_names=False)
prop = tab/tab.sum()
tab['NC_pct'],tab['Lu_pct'] = 100*prop.control,100*prop.Lu177
tab['fold'] = prop.Lu177/prop.control
tab.to_csv(out/'09A.csv')
f = pd.Index(pd.read_csv(o/'genes.csv').gene)
x = sp.load_npz(o/'log.npz')[ref.index.get_indexer(m.index)].tocsr()
assert x.shape==(len(m),len(f)) and f.is_unique
assert np.allclose(x.expm1().sum(1).A1,10000,rtol=.0001)
assert np.array_equal(x.getnnz(1),m.genes)
sources = pd.read_csv(d/'sources.csv',index_col=0)
def gmt(prefix):
    path = next(d.glob(prefix+'*.gmt'))
    assert sha256(path.read_bytes()).hexdigest()==sources.loc[path.name,'sha256']
    return {r[0]:set(r[2:]) for r in (s.split('\t') for s in path.read_text(encoding='utf8').splitlines())}
h = gmt('mh.all')
exclude = gmt('m5.go.bp')['GOBP_DNA_REPAIR'] | h['HALLMARK_DNA_REPAIR'] | {g for g in f if g.startswith('Parp')}
sets = {k:set(gs.split()) for k,gs in {
'S':'Mcm2 Mcm3 Mcm4 Mcm5 Mcm6 Mcm7 Rrm1 Rrm2 Tyms Gins2 Uhrf1 Cdc6 Cdc45 Prim1 Ccne2 Gmnn Slbp Mlf1ip Atad2 Gins1 Gins3 Gins4 Cdc7 Dtl E2f8 Ccna2 Cdca7 Hells',
'G2M':'Nusap1 Tpx2 Ndc80 Cks1b Cks2 Smc4 Cdc20 Ttk Bub1 Kif11 Anln Hmmr',
'Proliferation':'Mki67 Top2a Birc5 Cenpf Ube2c Ccnb1 Cdk1 Aurkb Cdc20 Tpx2 Cenpa',
'Stem markers':'Sox2 Klf4 Cd44 Prom1 Aldh1a1 Epcam Cd24a Sox9 Lgr5 Nanog Pou5f1 Thy1 Itga6',
'Anti-apoptosis':'Bcl2 Bcl2l1 Mcl1 Xiap Birc2 Birc3 Bcl2a1a Bcl2l2 Cflar',
'ROS detox':'Sod1 Sod2 Cat Gpx1 Gpx4 Gsr Prdx1 Prdx2 Prdx3 Prdx5 Prdx6 Txn1 Txn2',
'NRF2 targets':'Nqo1 Hmox1 Gclc Gclm Slc7a11 Txnrd1 Gsta1 Gsta2 Srxn1 G6pdx Me1',
'IRDS core':'Stat1 Isg15 Ifit1'}.items()}
sets['Hypoxia'] = h['HALLMARK_HYPOXIA']
sets['EMT'] = h['HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION']
det = x.getnnz(0)
mu = x.mean(0,dtype=float).A1
pool = (det>=30)&~f.isin(exclude.union(*sets.values()))&~f.str.match('^mt-|^Rp[sl][0-9]|^Hb[ab]-')
x = x.tocsc()
ix = np.flatnonzero(pool)
audit,genes,loo = [],[],[]
keys = ['Proliferation','Stem markers','Anti-apoptosis','Hypoxia','ROS detox','NRF2 targets','EMT','IRDS core']
for k in ['S','G2M']+keys:
    vals = []
    positives = []
    for g in sorted(sets[k]):
        j = f.get_indexer([g])[0]
        reason = 'excluded' if g in exclude else 'absent' if j<0 else 'sparse' if det[j]<30 else 'used'
        ctr = []
        if reason=='used':
            ctr = ix[np.argsort(abs(mu[ix]-mu[j]))[:30]]
            t = x[:,j].toarray().ravel()
            positives.append(t>0)
            vals.append(t-x[:,ctr].mean(1).A1)
            genes.append(pd.DataFrame(dict(state=m.state,group=m.group,value=t,pos=t>0)).groupby(['state','group']).agg(mean_log=('value','mean'),detected=('pos','mean')).reset_index().assign(module=k,gene=g))
        audit.append([k,g,reason,det[j] if j>=0 else 0,' '.join(f[list(ctr)])])
    assert len(vals)>=3,k
    m[k+'_hits'] = np.sum(positives,axis=0)
    m[k] = np.mean(vals,axis=0)
    print(k,len(vals))
    if len(vals)<25:
        for i,g in enumerate([r[1] for r in audit if r[0]==k and r[2]=='used']):
            z = pd.Series((m[k].values*len(vals)-vals[i])/(len(vals)-1),index=m.index)
            t = z.groupby([m.state,m.group]).mean().unstack()
            for s in t.index:
                loo.append([s,k,g,t.loc[s,'Lu177']-t.loc[s,'control']])
pd.DataFrame(audit,columns=['module','gene','status','cells','controls']).to_csv(out/'genes.csv',index=False)
pd.concat(genes).to_csv(out/'gene_means.csv',index=False)
pd.DataFrame(loo,columns=['state','module','omitted','delta']).to_csv(out/'leave_one_out.csv',index=False)
cut = m.loc[m.group=='control',['S','G2M']].quantile(.67).clip(lower=0)
m['phase'] = np.select([(m.S_hits>=2)&(m.S>cut.S)&(m.S>m.G2M),(m.G2M_hits>=2)&(m.G2M>cut.G2M)],['S-like','G2/M-like'],'Other')
pd.crosstab([m.state,m.group],m.phase).to_csv(out/'09B.csv')
m.to_csv(out/'cells.csv')
# Use a common cell-level SD, excluding shallow S6 from the reference.
r = m[m.state!='S6'][keys]
center,sd = r.mean(),r.std()
rows = []
for s,t in m.groupby('state'):
    a = t.groupby('group')[keys].mean()
    t = t.copy()
    t['bin'] = pd.qcut(t.umi,5,labels=False,duplicates='drop')
    for direction,strata in [('depth',['bin']),('phase_depth',['bin','phase'])]:
        diff = np.zeros(len(keys))
        total = 0
        for _,b in t.groupby(strata):
            w = b.group.value_counts().reindex(groups,fill_value=0).min()
            if w:
                temp = b.groupby('group')[keys].mean()
                diff += (temp.loc['Lu177']-temp.loc['control']).values*w
                total += w
        if direction=='depth':
            depth = diff/total/sd.values
    for i,k in enumerate(keys):
        nc,lu = a.loc[groups,k]
        rows.append([s,k,nc,lu,(lu-center[k])/sd[k],(lu-nc)/sd[k],depth[i],diff[i]/total/sd[k],total])
z = pd.DataFrame(rows,columns=['state','module','NC','Lu177','level','delta','depth','phase_depth','weight'])
z.to_csv(out/'09G.csv',index=False)
print(cut)
for col in ['level','delta','phase_depth']:
    print(z.pivot(index='module',columns='state',values=col).round(2).to_string())
