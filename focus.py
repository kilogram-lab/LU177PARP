from plots import *
m=pd.read_csv(o/'cells.csv')
x=sp.load_npz(o/'log.npz')
f=pd.Index(pd.read_csv(o/'genes.csv').gene)
def expr(t,genes):
    j=f.get_indexer(genes.split())
    assert min(j)>=0, np.array(genes.split())[j<0]
    return pd.DataFrame(x[t.index][:,j].toarray(),index=t.index,columns=genes.split())
tan=m.TAN.isin([0,1])
cd=m['T']==0
panel=['S100a8 S100a9 Csf3r Ly6g Lcn2 Ccl3 Ccl4 Cxcl2 Cxcl9 Cxcl10 Cd274 Arg1 Nos2 Il1b','Cd3d Cd8a Cd8b1 Ccr5 Cxcr3 Pdcd1 Havcr2 Lag3 Tox Gzmb Prf1 Ifng Tcf7']
fig,ax=plt.subplots(1,2,figsize=(16,6),layout='constrained')
rows=[]
for a,(label,sel),genes in zip(ax,[('Neutrophil-like',tan),('CD8 T-like',cd)],panel):
    for i,g in enumerate(groups):
        t=m[sel&(m.group==g)]
        y=expr(t,genes)
        p=(y>0).mean()*100
        print(g,label,len(t),len(t)/sum(m.group==g),p.round(1).to_dict())
        a.barh(np.arange(len(p))+.36*(i-.5),p,height=.35,color=colors[i],label=names[i])
        for k in p.index:
            rows.append(dict(group=g,lineage=label,n=len(t),share_all=len(t)/sum(m.group==g),gene=k,detected_pct=p[k],mean_log=y[k].mean()))
    a.set(yticks=range(len(p)),yticklabels=p.index,title=label,xlabel='Cells with detectable transcript (%)',xlim=(0,105))
    a.legend(frameon=False,loc='upper center',bbox_to_anchor=(.5,-.13),ncol=2)
    a.invert_yaxis()
save(fig,'07_immune')
pd.DataFrame(rows).to_csv(o/'immune.csv',index=False)
rows=[]
for key,sel in [('TAN',tan),('TAN_Csf3r',tan&(expr(m,'Csf3r').Csf3r>0)),('CD8',cd),('CD8_strict',cd&(expr(m,'Cd8b1').Cd8b1>0)&(expr(m,'Trac Cd3d').sum(axis=1)>0))]:
    for g in groups:
        t=m[sel&(m.group==g)]
        rows.append(dict(group=g,set=key,n=len(t),median_umi=t.umi.median(),sub0=sum(t.TAN==0) if key.startswith('TAN') else None,share_all=len(t)/sum(m.group==g)))
pd.DataFrame(rows).to_csv(o/'immune_sensitivity.csv',index=False)
sets={'Cycle':'Mki67 Top2a Birc5 Cenpf Ube2c Ccnb1 Cdk1 Aurkb Mcm2 Mcm5 Tyms Rrm2 Pcna',
'S':'Mcm3 Mcm4 Mcm6 Mcm7 Fen1 Rrm1 Gins2 Uhrf1 Cdc6 Cdc45 Pold3 Prim1',
'G2M':'Nusap1 Tpx2 Ndc80 Cks1b Cks2 Smc4 Cdc20 Ttk Bub1 Kif11 Anln Hmmr',
'SSBR':'Parp1 Parp2 Xrcc1 Lig3 Pnkp Aptx Tdp1',
'BER':'Polb Apex1 Ogg1 Neil1 Neil2 Ung Mpg Nthl1',
'RS':'Atr Atrip Chek1 Clspn Rpa1 Rpa2 Rpa3 Timeless Tipin Hus1 Rad17',
'HR':'Brca1 Brca2 Rad51 Palb2 Rad51ap1 Rad51c Rad51d Brip1 Bard1 Rad54l',
'NHEJ':'Xrcc5 Xrcc6 Prkdc Xrcc4 Lig4 Nhej1',
'DDR':'Cdkn1a Gadd45a Mdm2 Ddb2 Sesn1 Btg2 Rrm2b'}
u=m[m.cl.isin([0,1,2,3,6,7])].copy()
u['sub']=u.cell.map(pd.read_csv(o/'Tumor_sub.csv').set_index('cell')['sub'])
core=u['sub'].notna()
ref=core&(u.group=='control')
for k,v in sets.items():
    u[k]=expr(u,v).mean(axis=1)
u['phase']=np.select([(u.S>u.loc[ref,'S'].quantile(.67))&(u.S>u.G2M),u.G2M>u.loc[ref,'G2M'].quantile(.67)],['S-like','G2M-like'],'Other')
u['depth']=pd.cut(u.umi,[0,3000,6000,9000,12000,16000,np.inf])
print('zero SSBR',u[core].groupby('group').SSBR.apply(lambda a:(a==0).mean()))
stats=[]
for q in [.65,.75,.85]:
    u['cycling']=u.Cycle>u.loc[ref,'Cycle'].quantile(q)
    u['high']=u.SSBR>u.loc[ref,'SSBR'].quantile(q)
    u['both']=u.cycling&u.high
    for key,sel in [('core',core),('expanded',u.cl>=0),('S-like',core&(u.phase=='S-like')),('G2M-like',core&(u.phase=='G2M-like')),('exclude_sub5',core&(u['sub']!=5))]:
        for g,t in u[sel].groupby('group'):
            stats.append(dict(q=q,set=key,group=g,n=len(t),both_n=t.both.sum(),both_pct=t.both.mean()*100,cycle_n=t.cycling.sum(),high_in_cycle=t.loc[t.cycling,'high'].mean()*100,SSBR_cycling=t.loc[t.cycling,'SSBR'].mean(),**t[list(sets)].mean().to_dict()))
    if q==.75:u.to_csv(o/'scores.csv',index=False)
stats=pd.DataFrame(stats)
stats.to_csv(o/'repair.csv',index=False)
print(stats[stats.q==.75].round(4).to_string(index=False))
u=u[core]
u.groupby(['group','sub'])[list(sets)].agg(['size','mean']).to_csv(o/'sub_scores.csv')
b=u.groupby(['phase','depth','group'],observed=True).SSBR.agg(['mean','size']).unstack()
b.to_csv(o/'depth.csv')
w=b['size'].min(axis=1).where(b['size'].count(axis=1)==2,0)
print('depth and phase standardized',b['mean'].mul(w,axis=0).sum()/w.sum())
fig,axes=plt.subplots(1,2,figsize=(14,6),sharex=True,sharey=True,layout='constrained')
for g,name,a in zip(groups,names,axes):
    t=u[u.group==g]
    a.scatter(t.Cycle,t.SSBR,s=4,color=colors[groups.index(g)],alpha=.32,rasterized=True)
    a.axvline(u.loc[u.group=='control','Cycle'].quantile(.75),ls='--',color='k')
    a.axhline(u.loc[u.group=='control','SSBR'].quantile(.75),ls='--',color='k')
    val=stats.loc[(stats.q==.75)&(stats['set']=='core')&(stats.group==g),'both_pct'].iloc[0]
    a.set(xlabel='Cycling score',title=f'{name}   |   double high {val:.2f}%')
axes[0].set_ylabel('SSBR score')
save(fig,'08_repair')
