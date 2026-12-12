from lineage import *
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler
from sklearn.neighbors import NearestNeighbors
import igraph as ig,leidenalg as la
out=o/'LCN2'
rows=[]
for k in [10,5]:
    a=m[m.cl==k].copy()
    y=x[a.index]
    mu=y.mean(0).A1
    score=(y.power(2).mean(0).A1-mu**2)/(mu+.05)
    score[(y.getnnz(0)<10)|f.str.match('^mt-|^Rp[sl][0-9]|^Hb[ab]-')|f.isin(['Lcn2','Slc22a17','Lrp2','Cxcl9','Arg1','Folr2'])]=0
    h=np.argsort(-score)[:min(1200,sum(score>0))]
    pc=PCA(20,random_state=177,svd_solver='randomized').fit_transform(StandardScaler().fit_transform(y[:,h].toarray()).clip(-10,10))
    kn=NearestNeighbors(n_neighbors=20).fit(pc).kneighbors_graph()
    G=ig.Graph(n=len(a),edges=np.column_stack(sp.triu(kn.maximum(kn.T),1).nonzero()))
    a['sub']=la.find_partition(G,la.RBConfigurationVertexPartition,resolution_parameter=.45,seed=177).membership
    panel=get('Slc22a17 Lrp2 Col1a1 Col1a2 Dcn Pdgfra Acta2 Rgs5 Cspg4 Pdgfrb Pecam1 Ptprc Krt8 Cxcl9 Arg1 Folr2 Adgre1 C1qa H2-Aa Spp1 Mrc1 Il6 Cxcl10 Csf1r')>0
    panel['fibro']=panel[['Col1a1','Col1a2','Dcn','Pdgfra']].sum(axis=1)>=2
    panel['mural']=panel[['Rgs5','Cspg4','Pdgfrb']].sum(axis=1)>=2
    a=a.join(panel)
    a.to_csv(out/f'C{k}_cells.csv',index=False)
    for n,t in a.groupby('sub'):
        top=' '.join(f[h[np.argsort(-(x[t.index].mean(0).A1-mu)[h])[:10]]])
        print(k,n,len(t),t.Slc22a17.sum(),top)
        for g,b in t.groupby('group'):
            rows.append(dict(parent=k,sub=n,group=g,n=len(b),pct_parent=len(b)*100/sum(a.group==g),receptor_n=b.Slc22a17.sum(),top=top,**(100*b[panel.columns].mean()).to_dict()))
    print(a[a.Slc22a17].groupby('group')[['fibro','mural','Ptprc','Pecam1','Krt8']].sum())
s=pd.DataFrame(rows)
s.to_csv(out/'subclusters.csv',index=False)
print(s[['parent','sub','group','n','receptor_n','Slc22a17','fibro','mural','Cxcl9','Arg1','Folr2']].round(1).to_string(index=False))
for gene in ['Cxcl9','Arg1','Folr2','Slc22a17']:
    b=s[s.parent==(10 if gene=='Slc22a17' else 5)]
    w=b.pivot(index='sub',columns='group',values='n').fillna(0).min(axis=1)
    z=b.pivot(index='sub',columns='group',values=gene)
    print(gene,'shared',z.mul(w,axis=0).sum()/w.sum())
fig,axes=plt.subplots(1,3,figsize=(17,5),layout='constrained')
for ax,(parent,gene,title) in zip(axes,[(10,'Slc22a17','Stroma  |  Slc22a17'),(5,'Cxcl9','C5  |  Cxcl9'),(5,'Arg1','C5  |  Arg1')]):
    z=s[s.parent==parent].pivot(index='sub',columns='group',values=gene)
    for i,g in enumerate(groups):
        ax.barh(z.index+.36*(i-.5),z[g],.34,label=names[i],color=colors[i])
    ax.set(yticks=z.index,yticklabels=[f'C{parent}.{i}' for i in z.index],title=title,xlabel='Cells with detected RNA (%)')
    ax.invert_yaxis()
axes[1].legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.16))
save(fig,'new_Lcn2_stroma')
