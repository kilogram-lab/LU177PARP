from plots import o,plt,np,pd,colors,groups,names
from PIL import Image
import fitz
d=o/'tumor_v1'/'figure12_13'
m=pd.read_csv(d/'12_cells.csv')
s=pd.read_csv(d/'13_checks.csv')
q=s[s.metric=='Q75'].set_index('group').loc[groups]
assert q.both.tolist()==m.groupby('group').joint.sum().loc[groups].tolist()
files=[]
def save(fig,key):
    for ext in ['pdf','png']:
        fig.savefig(d/(key+'.'+ext),dpi=350)
    with Image.open(d/(key+'.png')) as im:
        assert min(im.info['dpi'])>349
    with fitz.open(d/(key+'.pdf')) as doc:
        assert all(doc[0].rect.contains(fitz.Rect(*w[:4])) for w in doc[0].get_text('words'))
    files.append(key)
    plt.close(fig)
fig,ax=plt.subplots(1,2,figsize=(13,6.5),sharex=True,sharey=True)
fig.subplots_adjust(left=.09,right=.97,bottom=.22,top=.79,wspace=.09)
fig.suptitle('12    S1 cells with high repair and replication stress scores',weight='bold',fontsize=19,y=.97)
for a,g,n,c in zip(ax,groups,names,colors):
    v=m[m.group==g].sort_values('joint')
    a.scatter(v['T'],v.R,c=np.where(v.joint,c,'#8195A6'),s=np.where(v.joint,15,7),lw=0,alpha=.68,rasterized=True)
    a.axvline(q.loc[g,'cutT'],ls='--',color='#485763',lw=1)
    a.axhline(q.loc[g,'cutR'],ls='--',color='#485763',lw=1)
    a.set_title(f'{n}    {v.joint.sum()} / {len(v):,}  ({100*v.joint.mean():.2f}%)',fontsize=16)
    a.set(xlim=(-.025,m['T'].max()*1.04),ylim=(-.025,m.R.max()*1.08))
    for i in [0,1]:
        for j in [0,1]:
            share=((v.th==i)&(v.rh==j)).mean()*100
            a.text([.03,.97][i],[.035,.965][j],f'{share:.2f}%',transform=a.transAxes,ha=['left','right'][i],va=['bottom','top'][j],fontsize=13,weight='bold',bbox=dict(facecolor='white',edgecolor='none',alpha=.9))
ax[0].set_ylabel('SSBR expression score')
fig.supxlabel('Replication stress expression score',y=.098)
fig.text(.5,.036,'Dashed lines mark the NC 75th percentiles. Colored points exceed both cutoffs. Each point represents one S1 cell.',ha='center',fontsize=12)
save(fig,'12_S1_joint')
fig,axes=plt.subplots(2,2,figsize=(14,9))
fig.subplots_adjust(left=.075,right=.98,bottom=.13,top=.85,hspace=.53,wspace=.23)
fig.suptitle('13    S1 co-occurrence across definitions and cell-cycle states',fontsize=19,weight='bold',y=.985)
def bars(a,z,labels,title,ymax):
    for i,(c,n) in enumerate(zip(colors,names)):
        b=a.bar(np.arange(len(labels))+(i-.5)*.38,z[i],width=.36,color=c,label=n)
        a.bar_label(b,fmt='%.2f',fontsize=11,padding=3)
    a.set(xticks=range(len(labels)),xticklabels=labels,ylim=(0,ymax),ylabel='S1 cells (%)')
    a.tick_params(axis='x',labelsize=12)
    a.set_title(title,fontsize=15,loc='left',weight='bold')
bars(axes[0,0],q[['balanced','conditional']].values,['Observed','Expected if independent'],'A    Phase and UMI balanced',13)
fig.legend(*axes[0,0].get_legend_handles_labels(),loc='upper center',bbox_to_anchor=(.5,.945),ncol=2)
p=pd.read_csv(d/'12_phase.csv').pivot(index='group',columns='phase',values='pct')
keys=['S-like','G2/M-like','Other']
bars(axes[0,1],p.loc[groups,keys].values,keys,'B    Dual-high fraction within each phase',23)
axes[0,1].set_ylabel('Cells within phase (%)')
a=axes[1,0]
for g,c in zip(groups,colors):
    v=s[(s.group==g)&s.metric.str.fullmatch('Q[0-9]+')]
    a.plot(v.metric,v.balanced,color=c,marker='o',lw=2)
a.set(ylabel='S1 cells (%)',ylim=(0,22))
a.set_title('C    Balanced fraction by NC cutoff',fontsize=15,loc='left',weight='bold')
v=s.pivot(index='group',columns='metric',values='pct')
bars(axes[1,1],v.loc[groups,['Q75','Q75 + Parp','strict']].values,['Dual-high','Dual-high\n+ Parp1/2','Strict\ndetection'],'D    Alternative definitions, unweighted',17)
fig.text(.5,.025,'Strict detection requires Parp1 or Parp2, another SSBR gene and at least two stress genes in one cell.',ha='center',fontsize=12)
save(fig,'13_S1_checks')
with fitz.open() as pdf:
    for k in files:
        with fitz.open(d/(k+'.pdf')) as doc:
            pdf.insert_pdf(doc)
    pdf.save(d/'12-13.pdf')
