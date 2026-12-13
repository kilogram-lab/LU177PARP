"""Render and validate the four v1 tumor figures."""
from plots import plt, np, pd, o, colors, groups, names, div, NPG
import fitz
from PIL import Image

d = o/'tumor_v1'
m = pd.read_csv(d/'07_cells.csv')
b = pd.read_csv(d/'08_composition.csv',index_col=0)
pal = dict(zip(b.index,[NPG[i] for i in [3,2,4,5,7,8,6]]))
markers = pd.read_csv(d/'07_markers.csv')
assert m.cell.is_unique and len(m)==23075
assert (pd.crosstab(m.state,m.group)[groups]==b[groups]).all().all()
def export(fig,key,labels):
    for ext in ['png','pdf']:
        fig.savefig(d/(key+'.'+ext),dpi=350,bbox_inches='tight',pad_inches=.16)
    plt.close(fig)
    with Image.open(d/(key+'.png')) as im:
        assert min(im.info['dpi'])>349
    with fitz.open(d/(key+'.pdf')) as doc:
        p = doc[0]
        assert all(s in p.get_text() for s in labels)
        assert all(p.rect.contains(fitz.Rect(*w[:4])) for w in p.get_text('words'))

def embedding(ax,a,title):
    a = a.sample(frac=1,random_state=177)
    ax.scatter(a.u,a.v,c=a.state.map(pal),s=4,lw=0,rasterized=True)
    for k,t in m.groupby('state'):
        ax.text(t.u.median(),t.v.median(),k,ha='center',va='center',weight='bold',
                bbox=dict(boxstyle='round,pad=.15',fc='white',alpha=.87,ec='none'))
    ax.set(xlim=(m.u.min()-.5,m.u.max()+.5),ylim=(m.v.min()-.5,m.v.max()+.5),
           xlabel='UMAP 1',ylabel='UMAP 2',xticks=[],yticks=[],title=title)

fig,(ax,r) = plt.subplots(1,2,figsize=(14,6),layout='constrained',width_ratios=[1,1.06])
embedding(ax,m,'Tumor cells  ·  23,075 cells')
r.axis('off')
r.set(xlim=(0,1),ylim=(-.55,6.7))
r.set_title('State markers')
desc = ['Mitotic','Mt1 / Mt2 high','Immediate early','Matrix associated','Histone rich','Nfkbia / Cxcl1 high','Low UMI']
summary = []
for i,k in enumerate(b.index):
    y = 6-i
    v = m[m.state==k]
    top = ', '.join(markers[markers.state==k].gene.head(4))
    summary.append([k,desc[i],len(v),v.umi.median(),v.genes.median(),top])
    r.scatter(.025,y,s=175,color=pal[k])
    r.text(.065,y,k,va='center',weight='bold')
    r.text(.17,y+.14,desc[i],va='center',weight='bold')
    r.text(.17,y-.21,top,va='center',fontsize=13,color='#475C70')
    r.text(.98,y+.14,f'{len(v):,}',ha='right',va='center')
    if i<6:
        r.axhline(y-.52,color='#E4EAF0',lw=.8)
pd.DataFrame(summary,columns=['state','description','cells','median_umi','median_genes','markers']).to_csv(d/'07_states.csv',index=False)
export(fig,'07_tumor_states',list(b.index))

fig,axes = plt.subplots(1,3,figsize=(17,5.65),layout='constrained')
r = axes[-1]
for i,(g,name) in enumerate(zip(groups,names)):
    embedding(axes[i],m[m.group==g],f'{name}  ·  {b[g].sum():,} cells')
    val = b[g+'_pct']
    assert np.isclose(val.sum(),100)
    bars = r.barh(np.arange(len(b))+(i-.5)*.38,val,height=.34,color=colors[i],label=name)
    r.bar_label(bars,fmt='%.2f%%',padding=4,fontsize=12)
r.set(yticks=range(len(b)),yticklabels=b.index,xlim=(0,34),xticks=[0,10,20,30],
      xlabel='Share of tumor cells (%)',title='State composition')
r.invert_yaxis()
r.legend(loc='lower right')
export(fig,'08_tumor_composition',[f'{v:.2f}%' for g in groups for v in b[g+'_pct']])

def heat(ax,data,title,v):
    ax.imshow(data,cmap=div,vmin=-v,vmax=v,aspect='auto')
    ax.set(yticks=range(len(data)),yticklabels=data.index,xticks=range(3),
           xticklabels=['All','Core','Matched'],title=title)
    ax.xaxis.tick_top()
    ax.tick_params(length=0,pad=7,labelsize=13)
    for s in ax.spines.values():
        s.set_visible(False)
    for i,row in enumerate(data.values):
        for j,z in enumerate(row):
            ax.text(j,i,f'{z:+.2f}',ha='center',va='center',fontsize=13,
                    color='white' if abs(z)>.92*v else '#172C42')
def note(fig,metric):
    fig.supxlabel(metric+'   |   Core excludes C0 and C6. Matched balances state and UMI depth.',fontsize=13)
a = pd.read_csv(d/'09_genes.csv',index_col=0).query('eligible')
fig,(ax,r) = plt.subplots(1,2,figsize=(13,6.6),layout='constrained',width_ratios=[1.3,1])
x = (a.control_cpm+a.Lu177_cpm)/2
ax.scatter(x,a.logFC,s=4,c='#869DB1',alpha=.4,lw=0,rasterized=True)
ax.axhline(0,color='#48617A',lw=1)
ax.set(xscale='log',xlabel='Mean expression (CPM)',ylabel='log₂ fold change  (Lu-177 / NC)',
       title=f'Library contrast  ·  {len(a):,} genes')
sel = a[x>=50]
genes = pd.concat([sel.head(6),sel.tail(6)])
ax.scatter(x[genes.index],genes.logFC,c=np.where(genes.logFC>0,colors[1],colors[0]),s=28,lw=0)
heat(r,genes[['logFC','core','matched']],'Extremes at mean CPM ≥ 50',1.55)
note(fig,'log₂ fold change, Lu-177 vs NC')
export(fig,'09_tumor_expression',list(genes.index))

t = pd.read_csv(d/'10_pathways.csv')
cols = ['ES_logFC','ES_core','ES_matched']
h = t[t.db=='Hallmark'].set_index('pathway')[cols]
h = pd.concat([h.head(5),h.tail(5)])
h.index = h.index.map(lambda x: {
    'E2F_TARGETS':'E2F targets', 'G2M_CHECKPOINT':'G2/M checkpoint',
    'MYC_TARGETS_V2':'MYC targets V2', 'MYC_TARGETS_V1':'MYC targets V1',
    'DNA_REPAIR':'DNA repair', 'IL6_JAK_STAT3_SIGNALING':'IL6 / JAK / STAT3',
    'NOTCH_SIGNALING':'Notch signaling','COAGULATION':'Coagulation',
    'INTERFERON_GAMMA_RESPONSE':'IFN-gamma response',
    'INTERFERON_ALPHA_RESPONSE':'IFN-alpha response'
}.get(x[9:],x[9:].replace('_',' ')))
p = t[t.db=='Panel'].set_index('pathway')[cols]
fig,axes = plt.subplots(1,2,figsize=(14,6.8),layout='constrained')
heat(axes[0],h,'Hallmark  ·  top and bottom five',1)
heat(axes[1],p,'Targeted gene sets',1)
note(fig,'Signed enrichment score (+ favors Lu-177)')
export(fig,'10_tumor_pathways',['DNA replication','SSBR','BER'])
