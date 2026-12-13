"""Publication exports from screen09.py; keep shallow S6 visible."""
from plots import o, plt, pd, np, div, colors, NPG, groups, names
from matplotlib.lines import Line2D
from matplotlib.colors import Normalize
from PIL import Image
import fitz
d = o/'tumor_v1'/'figure09'
m = pd.read_csv(d/'cells.csv')
b = pd.read_csv(d/'09A.csv',index_col=0)
z = pd.read_csv(d/'09G.csv')
states = b.index
pal = [NPG[i] for i in [3,2,4,5,7,8,6]]
files = []
def save(fig,key,ttl,note):
    fig.suptitle(key[:3]+'   '+ttl,weight='bold',fontsize=19,y=.975)
    fig.text(.5,.035,note,ha='center',fontsize=12,color='#46596C')
    for ext in ('pdf','png'):
        fig.savefig(d/(key+'.'+ext),dpi=350)
    plt.close(fig)
    with fitz.open(d/(key+'.pdf')) as pdf:
        p = pdf[0]
        assert all(p.rect.contains(fitz.Rect(*w[:4])) for w in p.get_text('words')),key
        assert all(k in p.get_text() for k in states)
    with Image.open(d/(key+'.png')) as im:
        assert min(im.info['dpi'])>349
    files.append(key)
fig,ax = plt.subplots(figsize=(11,5.9))
fig.subplots_adjust(left=.1,bottom=.21,top=.84,right=.94)
for i,(k,r) in enumerate(b.iterrows()):
    ax.barh(i,r.fold-1,left=1,height=.58,color=pal[i])
    sign = 1 if r.fold>1 else -1
    ax.text(r.fold+.02*sign,i,f'{r.fold:.2f}×',ha='left' if sign==1 else 'right',va='center')
    ax.text(1.98,i,f'{r.NC_pct:.2f}%',ha='right',va='center')
    ax.text(2.28,i,f'{r.Lu_pct:.2f}%',ha='right',va='center')
for x,n in zip([1.98,2.28],names):
    ax.text(x,-.81,n,ha='right',weight='bold',fontsize=13)
ax.axvline(1,lw=1,color='#425163')
ax.set(yticks=range(7),yticklabels=states,xlim=(.25,2.31),xticks=[.5,.75,1,1.25,1.5],xlabel='Lu-177 / NC share ratio')
ax.invert_yaxis()
save(fig,'09A_share','Relative abundance of tumor states','Denominator: all tumor cells in each library (NC 10,906 · Lu-177 12,169). A ratio of 1 indicates equal shares.')

p = pd.read_csv(d/'09B.csv',index_col=[0,1])[['S-like','G2/M-like','Other']]
p = p.div(p.sum(axis=1),axis=0)*100
p.to_csv(d/'09B_percent.csv')
fig,axes = plt.subplots(1,2,figsize=(15.5,6.4),sharey=True)
fig.subplots_adjust(left=.06,right=.975,top=.81,bottom=.2,wspace=.12)
for ax,g,n in zip(axes,groups,names):
    v = p.xs(g,level='group').loc[states]
    left = np.zeros(7)
    for key,c in zip(v,[NPG[2],NPG[3],'#E1E9EE']):
        ax.barh(states,v[key],left=left,color=c,height=.72,label=key)
        col = 110+18*list(v).index(key)
        ax.text(col,-.69,['S','G2/M','Other'][list(v).index(key)],ha='center',fontsize=11,weight='bold')
        for i,num in enumerate(v[key]):
            ax.text(col,i,f'{num:.1f}',va='center',ha='center',fontsize=11)
        left += v[key].values
    assert np.allclose(left,100)
    ax.set(xlim=(0,156),xticks=[0,25,50,75,100],title=n)
axes[0].invert_yaxis()
fig.legend(*axes[0].get_legend_handles_labels(),ncol=3,loc='lower center',bbox_to_anchor=(.5,.065))
save(fig,'09B_cycle','Cell-cycle profiles within states','Percent of cells within each state. Other includes unassigned cells.')

def legend(fig):
    fig.legend([Line2D([],[],color=c,lw=5) for c in colors],names,ncol=2,loc='upper center',bbox_to_anchor=(.5,.916))
for key,k,title in [('09C_stem','Stem markers','Stem-associated marker expression'),('09D_survival','Anti-apoptosis','Anti-apoptotic gene expression')]:
    fig,ax = plt.subplots(figsize=(11,5.8))
    fig.subplots_adjust(top=.79,bottom=.16,left=.105,right=.98)
    for i,g in enumerate(groups):
        y = [m.loc[(m.group==g)&(m.state==s),k].values for s in states]
        pos = np.arange(7)+(i-.5)*.38
        parts = ax.violinplot(y,positions=pos,widths=.36,showextrema=False,points=100)
        for body in parts['bodies']:
            body.set_facecolor(colors[i])
            body.set_alpha(.72)
        for j,t in zip(pos,y):
            ax.plot([j-.1,j+.1],[t.mean()]*2,color='#172C42',lw=2)
    ax.axhline(0,color='#68798C',ls=':',lw=.8)
    ax.set(xticks=range(7),xticklabels=states,ylabel='Expression score')
    legend(fig)
    save(fig,key,title,'Dark lines show means. Scores subtract expression-matched control genes. Interpret low-depth S6 cautiously.')


fig,axes = plt.subplots(1,3,figsize=(14,6.2),sharey=True)
fig.subplots_adjust(left=.065,right=.97,bottom=.205,top=.75,wspace=.12)
for ax,k in zip(axes,['Hypoxia','ROS detox','NRF2 targets']):
    a = z[z.module==k].set_index('state').loc[states]
    ax.hlines(range(7),a.level-a.delta,a.level,color='#91A0AC',lw=2)
    for xx,c,mark in zip([a.level-a.delta,a.level],colors,['o','D']):
        ax.scatter(xx,range(7),color=c,s=85,marker=mark,zorder=4,edgecolor='white',linewidth=.6)
    ax.axvline(0,ls=':',lw=1,color='#7A8690')
    ax.set(yticks=range(7),yticklabels=states,xlim=(-1.2,1.2),title=k)
axes[0].invert_yaxis()
fig.legend([Line2D([],[],marker=mark,color=c,ls='',ms=9) for c,mark in zip(colors,['o','D'])],names,loc='upper center',bbox_to_anchor=(.5,.917),ncol=2)
fig.text(.5,.094,'Mean score relative to pooled S0–S5 cells (SD)',ha='center',fontsize=14)
save(fig,'09E_stress','Hypoxia and antioxidant programs','Each line connects the NC and Lu-177 means for one state. S6 is shown but excluded from the reference.')

def heat(ax,a,title,scale,fmt='.2f'):
    ax.imshow(a,cmap=div,vmin=-scale,vmax=scale,aspect='auto')
    ax.set(xticks=range(7),xticklabels=states,yticks=range(len(a)),yticklabels=a.index,title=title)
    ax.xaxis.tick_top()
    ax.tick_params(length=0,pad=6,labelsize=12)
    ax.spines[:].set_visible(False)
    for i,row in enumerate(a.values):
        for j,v in enumerate(row):
            ax.text(j,i,format(0 if abs(v)<(.0005 if fmt==".3f" else .005) else v,fmt),ha='center',va='center',fontsize=11.5,color='white' if abs(v)>.86*scale else '#10253D')
    ax.axvline(5.5,color='white',lw=3)

g = pd.read_csv(d/'gene_means.csv').query("module=='IRDS core'")
p = g.pivot(index='gene',columns=['group','state'],values='detected')*100
p.to_csv(d/'09F_detection.csv')
fig,axes = plt.subplots(3,1,figsize=(11,8.2),gridspec_kw=dict(height_ratios=[3,3,1]))
fig.subplots_adjust(left=.12,right=.96,top=.83,bottom=.115,hspace=1.16)
for ax,gl,n in zip(axes,groups,names):
    a = p[gl].loc[['Stat1','Isg15','Ifit1'],states]
    heat(ax,a,n+'   ·   cells with detected transcript (%)',p.max().max())
    ax.images[0].set_cmap('Blues')
    ax.images[0].set_clim(0,p.max().max()*1.35)
core = z[z.module=='IRDS core'].set_index('state').loc[states]
heat(axes[-1],pd.DataFrame([core.delta.values],columns=states,index=['IRDS core']),'Three-gene score change (Lu-177 minus NC, SD)',.22,'.3f')
save(fig,'09F_IFN','Published resistance-associated IFN markers','Weichselbaum et al. (2008), three murine counterparts. This is not a validated response classifier.')

modules = z.module.unique()
fig,axes = plt.subplots(2,1,figsize=(12,10))
fig.subplots_adjust(left=.18,right=.97,top=.79,bottom=.11,hspace=.36)
for ax,c,title,limit in zip(axes,['level','delta'],['Lu-177 vs pooled reference (SD)','Lu-177 minus NC within each state (SD)'],[1.3,.55]):
    a = z.pivot(index='module',columns='state',values=c).loc[modules,states]
    heat(ax,a,title,limit)
fig.text(.18,.908,'Share ratio',ha='right',va='center',fontsize=12)
for j,v in enumerate(b.fold):
    fig.text(.18+.79*(j+.5)/7,.908,f'{v:.2f}×',weight='bold',ha='center',va='center',fontsize=12)
save(fig,'09G_profiles','Tumor-state profiles','Share ratio = Lu-177 / NC. Reference: pooled S0–S5 cells. Color limits: ±1.30 above and ±0.55 below. S6 has low UMI.')
assert len(files)==7
with fitz.open() as pdf:
    for k in files:
        with fitz.open(d/(k+'.pdf')) as doc:
            pdf.insert_pdf(doc)
    pdf.set_toc([[1,k,i+1] for i,k in enumerate(files)])
    pdf.save(d/'09A-G.pdf')
