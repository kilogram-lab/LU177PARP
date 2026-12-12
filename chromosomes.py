from lineage import *
import urllib.request,hashlib
path=d/'ncbiRefSeq.txt.gz'
if not path.exists():
    urllib.request.urlretrieve('https://hgdownload.soe.ucsc.edu/goldenPath/mm39/database/ncbiRefSeq.txt.gz',path)
print(hashlib.sha256(path.read_bytes()).hexdigest())
ref=pd.read_table(path,header=None,usecols=[2,4,12])
ref=ref[ref[2].isin(['chr'+str(i) for i in range(1,20)])].copy()
ref=ref[ref.groupby(12)[2].transform('nunique')==1].groupby(12).agg({2:'first',4:'median'})
ref['chr']=ref[2].str[3:].astype(int)
ref=ref.sort_values(['chr',4])
sets={'core':[1,2,3,7],'C0':[0],'C6':[6],'CAF':[10],'EC':[11],'T':[4],'TAM':[5],'basal':[13]}
rows={}
for g in groups:
    b=pd.Index(pd.read_csv(o/(g+'.csv')).barcode)
    r=sp.load_npz(o/(g+'.npz')).T.tocsr()
    for k,cl in sets.items():
        t=m[(m.group==g)&m.cl.isin(cl)]
        sums=r[b.get_indexer(t.barcode)].sum(0).A1
        rows[g,k]=1e6*sums/sums.sum()
v=pd.DataFrame(rows,index=f)
ref=ref.loc[ref.index.intersection(v.index[v.median(axis=1)>=5],sort=False)]
ref['bin']=ref.groupby('chr').cumcount()//100
ref=ref[ref.groupby(['chr','bin']).chr.transform('size')>=50]
print(len(ref))
ref.to_csv(d/'gene_positions.csv')
all_profiles=[];results=[]
for fold in [0,1,2]:
    sub=ref if fold==2 else ref.iloc[fold::2]
    y=np.log2(1+v.loc[sub.index])
    # Ratio to a single shared normal panel; report alternate controls separately.
    for control in [['T','TAM','CAF','EC'],['T','TAM'],['CAF','EC']]:
        z=y.sub(y.loc[:,pd.IndexSlice[:,control]].mean(axis=1),axis=0).clip(-2,2)
        z=z.groupby([sub.chr,sub.bin]).mean()
        z=z-z.mean()
        if fold==2 and len(control)==4:
            z.to_csv(d/'profiles.csv')
            fig,a=plt.subplots(figsize=(15,6),layout='constrained')
            im=a.imshow(z.T,cmap='RdBu_r',vmin=-.5,vmax=.5,aspect='auto')
            a.set(yticks=range(len(z.columns)),yticklabels=[g+' '+k for g,k in z.columns],title='Autosomal RNA patterns   |   100-gene bins, centered log2 ratios')
            tick=[];lab=[]
            for chrom in z.index.levels[0]:
                pos=np.where(z.index.get_level_values(0)==chrom)[0]
                if len(pos):
                    a.axvline(pos[0]-.5,color='white',lw=.7)
                    tick.append(pos.mean());lab.append(chrom)
            a.set(xticks=tick,xticklabels=lab,xlabel='Mouse chromosome')
            fig.colorbar(im,ax=a)
            save(fig,'round2/13_chromosomes')
        if fold==0:all_profiles.append(z)
        if fold==1:
            first=all_profiles.pop(0)
            for g,h in [groups,groups[::-1]]:
                for k in sets:
                    results.append(dict(reference='+'.join(control),group=g,query=k,**{l:z[g,k].corr(first[h,l]) for l in sets}))
res=pd.DataFrame(results)
res.to_csv(d/'similarity.csv',index=False)
print(res[res['query'].isin(['C0','C6','core'])].round(2).to_string(index=False))
a=get('Krt8 Krt18 Sox9 Rhox5 Itga6 Dpt Col3a1 Pdgfra Dcn Col1a1 Col1a2 Ptprc Csf1r Pecam1')>0
a['epi2']=a.iloc[:,:5].sum(axis=1)>=2
a['CAF2']=a[['Pdgfra','Dcn','Col1a1','Col1a2']].sum(axis=1)>=2
a['epi_and_Dpt']=a.epi2&a.Dpt
a['dual']=a.epi2&a.CAF2
a['corelike']=a.epi2&~a.CAF2&~a.Ptprc&~a.Pecam1
a.index=m.cell
a.to_csv(d/'epithelial.csv')
b=a.groupby([m.group.values,m.cl.values]).mean()
b.to_csv(d/'epithelial_summary.csv')
print(b.loc[pd.IndexSlice[:,[0,1,6,10]],:].iloc[:,-5:].round(3))
