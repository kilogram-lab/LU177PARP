from lineage import *
t=pd.read_csv(d/'myeloid_cells.csv')
t=t[t.state.isin(['N0','N1'])]
fig,axes=plt.subplots(1,3,figsize=(19,6),layout='constrained')
rows=[]
for label,sel in [('All',t.state.notna()),('1+ markers',t.gate),('2+ markers',t.strict)]:
    for g in groups:
        v=t[sel&(t.group==g)]
        rows.append(dict(group=g,criteria=label,N0=sum(v.state=='N0'),total=len(v),pct=100*(v.state=='N0').mean()))
z=pd.DataFrame(rows)
z.to_csv(d/'gates.csv',index=False)
r=pd.read_csv(d/'equal_depth.csv')
for i,g in enumerate(groups):
    a=axes[0]
    y=np.arange(3)+.36*(i-.5)
    v=z[z.group==g]
    a.barh(y,v.pct,.34,color=colors[i],label=names[i])
    for pos,row in zip(y,v.itertuples()):a.text(row.pct+1,pos,f'{row.N0}/{row.total}',va='center',fontsize=12)
    a.set(yticks=range(3),yticklabels=v.criteria,xlim=(0,100),xlabel='N0 share (%)',title='Lineage sensitivity')
    for ax,state,genes,mx in [(axes[1],'N0',['Ccl3','Ccl4','Lcn2'],100),(axes[2],'T0',['Ccr5','Cxcr3','Pdcd1'],20)]:
        v=r[(r.group==g)&(r.state==state)].set_index('gene').loc[genes]
        ax.barh(y,v.expected*100,.34,color=colors[i])
        ax.set(yticks=range(3),yticklabels=genes,xlim=(0,mx),xlabel='Expected detection (%)',title=('N0 | 800 UMI' if state=='N0' else 'CD8-like | 1,200 UMI'))
for a in axes:a.invert_yaxis()
axes[0].legend(loc='upper center',bbox_to_anchor=(.5,-.13),ncol=2,frameon=False)
save(fig,'round2/16_overview')
