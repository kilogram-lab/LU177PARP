from plots import *
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
d=o/'round2'
d.mkdir(exist_ok=True)
m=pd.read_csv(o/'cells.csv')
x=sp.load_npz(o/'log.npz')
f=pd.Index(pd.read_csv(o/'genes.csv').gene)
assert len(m)==x.shape[0] and f.is_unique
m['state']=m.type
m.loc[m.cl==5,'state']='C5'
for k in range(3):m.loc[m.TAN==k,'state']='N'+str(k)
for k in range(6):m.loc[m['T']==k,'state']='T'+str(k)
def get(genes):
    a=genes.split()
    j=f.get_indexer(a)
    if min(j)<0:print('missing',np.array(a)[j<0])
    return pd.DataFrame(x[:,j[j>=0]].toarray(),columns=np.array(a)[j>=0])
def plot(z,title,file,fmt='.1f'):
    fig,a=plt.subplots(figsize=(max(9,z.shape[1]*1.55),max(4,z.shape[0]*.54+2)),layout='constrained')
    im=a.imshow(z,cmap='Blues',aspect='auto',vmin=0)
    a.set(xticks=range(len(z.columns)),xticklabels=z.columns,yticks=range(len(z)),yticklabels=z.index,title=title)
    a.tick_params(axis='x',rotation=35)
    for i,r in enumerate(z.values):
        for j,v in enumerate(r):a.text(j,i,format(v,fmt),ha='center',va='center',color='white' if v>z.max().max()*.55 else 'black',fontsize=12)
    save(fig,'round2/'+file)
if __name__=='__main__':
    mods={'Gran':'Csf3r Cxcr2 Retnlg Ly6g Mmp8 Ngp Camp Ltf Elane Mpo Cebpe Gfi1 Wfdc21 Mmp9',
    'Mac':'C1qa C1qb C1qc Adgre1 Csf1r Mertk Fcgr1 Ms4a7 Apoe Mafb',
    'Mono':'Ccr2 Ly6c2 Fcgr1 Csf1r Ms4a7',
    'DC':'Flt3 Zbtb46 Xcr1 Clec9a Cd209a',
    'Epi':'Krt8 Krt18 Krt19 Rhox5',
    'Ccl3/Ccl4/Lcn2':'Ccl3 Ccl4 Lcn2','Hypoxia':'Hilpda Slc2a1 Bnip3 Pdk1 Vegfa Ldha Egln3 Adm',
    'Oxidase':'Cybb Ncf1 Ncf2 Ncf4 Cyba Rac2',
    'IFN':'Isg15 Ifit1 Ifit2 Ifit3 Rsad2 Irf7 Oas1a Mx1',
    'Inflammation':'Il1b Tnf Nfkbia Cxcl2 Il1rn',
    'Suppression candidates':'Arg1 Nos2 Cd274 Tgfb1 Il10',
    'Stress':'Fos Jun Egr1 Hspa1a Hspa1b Dusp1'}
    t=m[m.state.isin(['N0','N1','N2','C5'])].copy()
    raw={}
    for k,v in mods.items():
        y=get(v).loc[t.index]
        raw[k]=y
        t[k]=y.mean(axis=1)
        t[k+'_n']=(y>0).sum(axis=1)
    t['gate']=(t.Gran_n>=1)&(t.Mac_n==0)
    t['strict']=(t.Gran_n>=2)&(t.Mac_n==0)
    t['triple']=(t['Ccl3/Ccl4/Lcn2_n']==3)
    t['two']=(t['Ccl3/Ccl4/Lcn2_n']>=2)
    t['linked']=t.gate&t.two
    t['Cstb_Ccl3']=(get('Cstb Ccl3').loc[t.index]>0).all(axis=1)
    feats=(pd.concat([raw['Gran'],raw['Mac'],raw['Mono'],raw['DC']],axis=1)>0).astype(int)
    feats=feats.loc[:,~feats.columns.duplicated()]
    for g in groups:
        train=(t.group!=g)&t.state.isin(['N1','C5'])
        model=LogisticRegression(class_weight='balanced',random_state=177).fit(feats[train],t.state[train]=='N1')
        ix=t.group==g
        t.loc[ix,'similarity']=model.predict_proba(feats[ix])[:,1]
        test=ix&t.state.isin(['N1','C5'])
        print(g,'held-out AUC',roc_auc_score(t.state[test]=='N1',t.similarity[test]))
    cols=['gate','strict','two','triple','linked','Cstb_Ccl3','similarity']
    a=t.groupby(['state','group'])
    s=a[cols+list(mods)].mean()
    s['n']=a.size()
    s['umi']=a.umi.median()
    s.to_csv(d/'identity.csv')
    print(s[cols+['n','umi']].round(3))
    print(s[list(mods)[5:]].round(3).to_string())
    t.to_csv(d/'myeloid_cells.csv',index=False)
    y=pd.concat(raw.values(),axis=1)
    y.loc[:,~y.columns.duplicated()].gt(0).groupby([t.state,t.group]).mean().to_csv(d/'markers.csv')
    for k in ['gate','strict','two','linked']:
        print(k,pd.crosstab(t.loc[t[k],'state'],t.loc[t[k],'group']))
    z=s.reindex(pd.MultiIndex.from_product([['N0','N1','C5'],groups])).copy()
    z.index=[i+' '+('NC' if g=='control' else 'Lu') for i,g in z.index]
    plot(z[cols[:6]].rename(columns=dict(gate='Gran 1+ / Mac 0',strict='Gran 2+ / Mac 0',two='Panel 2+',triple='Panel 3',linked='Gate & panel 2+',Cstb_Ccl3='Cstb & Ccl3')).T*100,'Marker co-detection (%)   |   N0, N1 and C5','11_identity')
    plot(z[list(mods)[5:]].T,'Mean log-normalized RNA per gene','12_programs','.2f')
