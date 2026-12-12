from lineage import *
u=pd.read_csv(o/'scores.csv').set_index('cell')
a=pd.read_csv(d/'epithelial.csv',index_col=0).loc[u.index]
core=u.cl.isin([1,2,3,7])
mods=['SSBR','BER','RS','HR','NHEJ','DDR','both']
v=get('Parp1 Parp2 Xrcc1 Lig3 Pnkp Aptx Tdp1 Polb Apex1 Atr Chek1 Rpa1 Rpa2 Clspn Rad51 Cdkn1a Gadd45a')
v.index=m.cell
u=u.join(v)
cols=mods+list(v)
u['bin']=pd.qcut(u.umi,5,labels=False)
u['cy']=pd.qcut(u.Cycle.rank(method='average'),5,duplicates='drop',labels=False)
res=[]
for name,mask in [('Core',core),('Expanded',u.cl>=0),('Epi gate',a.corelike),('C0',u.cl==0),('C6',u.cl==6),('Core cycling',core&u.cycling),('C1',u.cl==1),('C7',u.cl==7)]:
    y=u[mask]
    for bins in [[],['cl','phase','bin'],['cl','cy','bin']]:
        if not bins:
            z=y.groupby('group')[cols].mean()
            size=y.groupby('group').size()
        else:
            b=y.groupby(bins+['group'],observed=True)
            w=b.size().unstack().fillna(0).min(axis=1)
            w=w[w>=5]
            size=dict.fromkeys(groups,w.sum())
            z=b[cols].mean().unstack().loc[w.index].mul(w,axis=0).sum().unstack(0)/w.sum()
        for g in groups:
            res.append(dict(scope=name,strata='+'.join(bins) or 'raw',group=g,n=size[g],**z.loc[g].to_dict()))
r=pd.DataFrame(res)
r.to_csv(d/'repair_matched.csv',index=False)
r['both']*=100
for mode,b in r.groupby('strata'):
    z=b.pivot(index='scope',columns='group',values=mods)
    delta=z.xs('Lu177',axis=1,level=1)-z.xs('control',axis=1,level=1)
    print(mode,delta.round(4).to_string())
    if mode=='cl+phase+bin':
        print(b[b.scope.isin(['Core','Expanded'])].round(4).to_string(index=False))
        fig,ax=plt.subplots(1,2,figsize=(14,6),layout='constrained',gridspec_kw={'width_ratios':[3,1]})
        for a,keys,title in zip(ax,[mods[:-1],['both']],['Mean score difference','Double high (pp)']):
            mat=delta[keys]
            mx=abs(mat.values).max()
            im=a.imshow(mat,cmap='RdBu_r',vmin=-mx,vmax=mx,aspect='auto')
            a.set(xticks=range(len(keys)),xticklabels=keys,yticks=range(len(mat)),yticklabels=mat.index,title=title)
            for i,row in enumerate(mat.values):
                for j,val in enumerate(row):a.text(j,i,f'{val:+.3f}',ha='center',va='center',color='white' if abs(val)>mx*.6 else 'black',fontsize=12)
        fig.suptitle('Lu-177 minus NC   |   matched by cluster, phase proxy and UMI bin')
        save(fig,'round2/15_repair')
