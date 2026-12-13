"""Figures 10 and 11 for Figure 09 candidates."""
from plots import pd,np,plt,o,colors,div
import fitz
from PIL import Image
from textwrap import fill
d = o/'tumor_v1'/'figure10_11'
states = ['S0','S1','S4','S5']
t = pd.read_csv(d/'11_GSEA.csv').dropna(subset=['logFC'])
s1 = t[t.state=='S1'].set_index('pathway')
a = {s:pd.read_csv(d/('10_'+s+'.csv'),index_col=0).query('eligible') for s in states}
files = []
def save(fig,key,title,note):
    fig.suptitle(key[:3]+'   '+title,fontsize=20,weight='bold',y=.98)
    fig.text(.5,.025,note,ha='center',fontsize=12)
    for ext in ['pdf','png']:
        fig.savefig(d/(key+'.'+ext),dpi=350)
    plt.close(fig)
    with Image.open(d/(key+'.png')) as im:
        assert min(im.info['dpi'])>349
    with fitz.open(d/(key+'.pdf')) as doc:
        assert all(doc[0].rect.contains(fitz.Rect(*w[:4])) for w in doc[0].get_text('words')),key
    files.append(key)
fig,axes = plt.subplots(2,2,figsize=(13,8),sharex=True,sharey=True)
fig.subplots_adjust(left=.08,right=.98,top=.85,bottom=.16,wspace=.1,hspace=.34)
for ax,(s,v) in zip(axes.flat,a.items()):
    for k,c in zip(['other','up','down'],['#B3C1CA',colors[1],colors[0]]):
        sub = v[v.screen==k]
        ax.scatter(np.log10(sub.mean_cpm),sub.logFC,c=c,s=5,alpha=.64,lw=0,rasterized=True)
    for cut in [-.5,.5]:
        ax.axhline(cut,lw=.7,ls='--',color='#536778')
    ax.set_title(f"{s}    {len(v):,} genes     {(v.screen=='up').sum()} higher  /  {(v.screen=='down').sum()} lower",fontsize=14)
fig.supylabel('log₂ fold change (Lu-177 / NC)',x=.012)
fig.supxlabel('log₁₀ mean CPM',y=.069)
save(fig,'10A_expression','Within-state expression changes','Red: log₂FC ≥ 0.5     Blue: log₂FC ≤ −0.5     Grey: between cutoffs. These are descriptive thresholds.')

def heat(ax,z,ttl,lim):
    ax.imshow(z,cmap=div,vmin=-lim,vmax=lim,aspect='auto')
    ax.set(xticks=range(z.shape[1]),xticklabels=z.columns,yticks=range(len(z)),yticklabels=z.index,title=ttl)
    ax.tick_params(length=0,pad=6,labelsize=12)
    ax.xaxis.tick_top()
    ax.spines[:].set_visible(False)
    for i,row in enumerate(z.values):
        for j,n in enumerate(row):
            text = '–' if pd.isna(n) else '0.00' if abs(n)<.005 else f'{n:+.2f}'
            ax.text(j,i,text,ha='center',va='center',fontsize=12,color='white' if abs(n)>.86*lim else '#10243C')
    if 'S1' in z.columns:
        ax.get_xticklabels()[1].set_weight('bold')
v = a['S1'].query('mean_cpm>=50')
frame = pd.DataFrame({k:g.logFC for k,g in a.items()})
fig,axes = plt.subplots(1,2,figsize=(13,7.8))
fig.subplots_adjust(left=.12,right=.98,top=.81,bottom=.1,wspace=.4)
heat(axes[0],frame.loc[pd.concat([v.head(6),v.tail(6)]).index],'S1 expression extremes',1.5)
heat(axes[1],frame.loc['Parp1 Parp2 Xrcc1 Lig3 Pnkp Aptx Tdp1 Apex1 Rpa1 Chek1 Atr Rad51'.split()],'Selected mechanism genes',1.5)
save(fig,'10B_genes','Gene-level contrasts across four states','Lu-177 vs NC, log₂FC. Left: six genes per direction at S1 mean CPM ≥ 50. Right: prespecified genes without a fold-change filter.')

targets = ['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT','HALLMARK_DNA_REPAIR','mmu03030 DNA replication',
           'mmu03430 Mismatch repair','mmu03460 Fanconi anemia pathway','GOBP_DNA_REPLICATION','GOBP_BASE_EXCISION_REPAIR',
           'mmu03410 Base excision repair','REACTOME_ACTIVATION_OF_ATR_IN_RESPONSE_TO_REPLICATION_STRESS',
           'REACTOME_DNA_REPAIR','Replication stress','SSBR','BER','HR','DDR']
labels = ['E2F targets · Hallmark','G2/M · Hallmark','DNA repair · Hallmark','Replication · KEGG','Mismatch repair · KEGG',
          'Fanconi anemia · KEGG','Replication · GO','BER · GO','BER · KEGG','ATR response · Reactome',
          'DNA repair · Reactome','Replication stress','SSBR','BER','HR','DDR']
fig,axes = plt.subplots(1,2,figsize=(14,8.4),gridspec_kw={'width_ratios':[1,.8]})
fig.subplots_adjust(left=.225,right=.985,top=.825,bottom=.1,wspace=.14)
z = t.pivot(index='pathway',columns='state',values='logFC').loc[targets,states]
q = s1.loc[targets,['logFC','balanced','noncycle']]
z.index = q.index = labels
q.columns = ['Raw','Balanced','Filtered']
heat(axes[0],z,'Within-state ES',1)
heat(axes[1],q,'S1 sensitivity checks',1)
axes[1].tick_params(labelleft=False)
for ax in axes:
    ax.axhline(10.5,color='white',lw=3)
save(fig,'11A_pathways','Ranked enrichment across tumor states','Balanced: phase and UMI weighting. Filtered: also remove E2F and G2/M genes. Dashes indicate insufficient coverage.')

curves = pd.read_csv(d/'11_S1_curves.csv')
fig,axes = plt.subplots(2,2,figsize=(13,8))
fig.subplots_adjust(left=.08,right=.98,top=.84,bottom=.16,wspace=.16,hspace=.4)
for ax,i in zip(axes.flat,[0,9,2,8]):
    for mode,c,n in [('logFC','#E64B35','Raw'),('balanced','#3C5488','Balanced')]:
        sub = curves[(curves.pathway==targets[i])&(curves['mode']==mode)]
        xx = np.linspace(0,100,len(sub))
        ax.plot(xx,sub.running,c=c,lw=1.8,label=f'{n}  {s1.loc[targets[i],mode]:+.2f}')
        if mode=='logFC':
            ax.vlines(xx[sub.hit],-.19,-.135,color='#536778',lw=.6)
    ax.axhline(0,c='grey',lw=.6)
    ax.set(xlim=(0,100),ylim=(-.22,.82),title=labels[i])
    ax.legend(loc='upper right',fontsize=10)
fig.supylabel('Running enrichment score',x=.012)
fig.supxlabel('Lu-177 higher      ←      Gene rank (%)      →      NC higher',y=.067)
save(fig,'11B_S1_GSEA','S1  ·  ranked gene-set enrichment','Ticks mark gene-set members on the raw ranking. Legend values are signed ES, without group-level inference.')

def short(x):
    return fill(x.split(' ',1)[1] if x.startswith('mmu') else x[5:].replace('_',' ').capitalize(),39)
fig,axes = plt.subplots(2,2,figsize=(17,10))
fig.subplots_adjust(left=.237,right=.985,top=.87,bottom=.09,wspace=1.12,hspace=.36)
rows = []
for i,db in enumerate(['GO_BP','KEGG']):
    for j,side in enumerate(['up','down']):
        ax = axes[i,j]
        v = s1[(s1.db==db)&(s1[side+'_n']>=5)].nlargest(5,side+'_fold')
        rows.append(v.assign(direction=side))
        ax.barh(range(len(v)),v[side+'_fold'],height=.54,color=colors[1-j])
        for ix,(_,row) in enumerate(v.iterrows()):
            ax.text(row[side+'_fold']+.16,ix,f"{row[side+'_fold']:.2f}×  ({int(row[side+'_n'])})",va='center',fontsize=11)
        ax.set(yticks=range(len(v)),yticklabels=[short(n) for n in v.index],xlim=(0,[14,8][i]),
               title=['GO biological process','KEGG'][i]+'  ·  '+['higher','lower'][j])
        ax.tick_params(axis='y',labelsize=10,length=0)
        ax.invert_yaxis()
pd.concat(rows).to_csv(d/'11C_terms.csv')
save(fig,'11C_S1_GO_KEGG','S1  ·  over-representation among screened genes','Top five by observed / expected overlap, with ≥5 genes per term. Counts in parentheses. Background: 13,280 eligible genes.')
with fitz.open() as pdf:
    for k in files:
        with fitz.open(d/(k+'.pdf')) as page:
            pdf.insert_pdf(page)
    pdf.set_toc([[1,k,i+1] for i,k in enumerate(files)])
    pdf.save(d/'10-11.pdf')
