"""Build the three main figures and an explicit supplement from frozen results."""
from plots import o,plt,np,pd,colors,names,groups,NPG,div
from PIL import Image
import fitz,shutil,hashlib
from scipy import sparse
d=o/'tumor_v1'
a,b,c=[d/k for k in ['figure09','figure10_11','figure12_13']]
root=o.parent/'04output'
main,sup,tables=[root/k for k in ['01_Main','02_Supplement','03_Tables']]
for p in [main,sup,tables]:
    p.mkdir(exist_ok=True,parents=True)
m=pd.read_csv(d/'07_cells.csv')
comp=pd.read_csv(d/'08_composition.csv',index_col=0)
p=pd.read_csv(a/'09B_percent.csv')
assert len(m)==23075 and m.cell.is_unique
pd.testing.assert_frame_equal(pd.crosstab(m.state,m.group)[groups],comp[groups],check_names=False)
states=comp.index
pal=dict(zip(states,[NPG[i] for i in [3,2,4,5,7,8,6]]))
plt.rcParams.update({'font.size':10,'axes.labelsize':10,'axes.titlesize':12,'axes.titlepad':8,'legend.fontsize':9})
def title(ax,key,label):
    ax.set_title(key+'   '+label,loc='left',weight='bold')
def save(fig,key):
    for ext in ['pdf','png']:
        fig.savefig(main/(key+'.'+ext),dpi=350)
    plt.close(fig)
def embed(ax,v):
    v=v.sample(frac=1,random_state=177)
    ax.scatter(v.u,v.v,c=v.state.map(pal),s=1.9,lw=0,rasterized=True)
    for k,g in m.groupby('state'):
        ax.text(g.u.median(),g.v.median(),k,ha='center',va='center',weight='bold',
                bbox=dict(fc='white',ec='none',alpha=.9,pad=1))
    ax.set(xlim=(m.u.min()-.5,m.u.max()+.5),ylim=(m.v.min()-.5,m.v.max()+.5),xticks=[],yticks=[],xlabel='UMAP 1',ylabel='UMAP 2')
fig,axes=plt.subplots(4,2,figsize=(10.6,14.5),layout='constrained')
ax=axes[0,0]
embed(ax,m)
title(ax,'A','Tumor compartment  ·  23,075 cells')
ax=axes[0,1]
title(ax,'B','Tumor states and representative markers')
labels=['Top2a-high mitotic','Mt1/Mt2-high','Fos-high immediate early',
        'Sparc-high matrix-associated','H2az1-high histone-rich',
        'Nfkbia/Cxcl1-high','Low-UMI, unresolved']
markers=['Top2a, Ube2c, Hmgb2','Mt1, Mt2, Eif4ebp1, Odc1','Fos, Fosb, Btg2',
         'Sparc, Mgp, Cst3','H2az1, H2ac24, Hmgb2','Nfkbia, Cxcl1, Nfkb1','Cmss1, Cdk8, Gphn']
info=pd.read_csv(d/'07_states.csv')
assert list(info.state)==list(states)
info['description']=labels
info['markers']=markers
info.to_csv(tables/'07_named_states.csv',index=False)
ax.axis('off')
for i,r in info.iterrows():
    y=.93-i*.143
    ax.scatter(.03,y,s=80,c=pal[r.state])
    ax.text(.075,y,r.state,va='center',weight='bold')
    ax.text(.16,y+.027,r.description,weight='bold',va='center')
    ax.text(.16,y-.032,r.markers,va='center',fontsize=9)
    ax.text(.99,y,f'{r.cells:,}',ha='right',va='center')
ax.set(xlim=(0,1),ylim=(0,1))
for i,g in enumerate(groups):
    ax=axes[1,i]
    embed(ax,m[m.group==g])
    title(ax,'CD'[i],names[i]+f'  ·  {comp[g].sum():,} cells')
for j,ax in enumerate(axes[2]):
    for i,g in enumerate(groups):
        vals=comp[g+'_pct'] if j==0 else 100-p[p.group==g].set_index('state').loc[states,'Other']
        bars=ax.barh(np.arange(7)+(i-.5)*.37,vals,height=.34,color=colors[i],label=names[i])
        ax.bar_label(bars,fmt='%.1f',padding=3,fontsize=8)
    ax.set(yticks=range(7),yticklabels=states,xlim=(0,[32,116][j]),xlabel=['Share of tumor cells (%)','S-like or G2/M-like cells within state (%)'][j])
    ax.invert_yaxis()
    ax.legend(loc='lower right',facecolor='white',framealpha=1)
    title(ax,'EF'[j],['Relative abundance','Cycling profiles'][j])
scores=pd.read_csv(a/'cells.csv',usecols=['state','group','Proliferation'])
ref=scores.loc[scores.state!='S6','Proliferation']
means=scores.groupby(['state','group']).Proliferation.mean().unstack().loc[states,groups]
levels=(means-ref.mean())/ref.std()
delta=levels[groups[1]]-levels[groups[0]]
check=pd.read_csv(a/'09G.csv').query("module=='Proliferation'").set_index('state').loc[states]
np.testing.assert_allclose(delta,check.delta,atol=1e-6)
np.testing.assert_allclose(levels[groups[1]],check.level,atol=1e-6)
ax=axes[3,0]
title(ax,'G','Proliferation score by library')
ax.axvline(0,color='0.75',lw=.8)
for j,g in enumerate(groups):
    ax.scatter(levels[g],np.arange(7)+(j-.5)*.24,s=38,c=colors[j],label=names[j])
ax.set(yticks=range(7),yticklabels=states,xlim=(-.95,1.42),xlabel='Mean score relative to pooled S0–S5 (SD)')
ax.invert_yaxis()
ax.legend(loc='lower right',ncol=2)
ax=axes[3,1]
title(ax,'H','Within-state proliferation score difference')
ax.axvline(0,color='0.65',lw=.9)
bars=ax.barh(range(7),delta,color=[pal[k] for k in states],height=.57)
ax.bar_label(bars,labels=[f'{x:+.3f}' if abs(x)>=.0005 else '≈0.000' for x in delta],padding=4)
ax.set(yticks=range(7),yticklabels=states,xlim=(-.06,.32),xlabel='Lu-177 minus NC (reference SD)')
ax.invert_yaxis()
save(fig,'02_Tumor_states')
fig=plt.figure(figsize=(11.3,12),layout='constrained')
grid=fig.add_gridspec(3,2,height_ratios=[1.05,1,.97])
def heat(ax,z,limit):
    ax.imshow(z,cmap=div,vmin=-limit,vmax=limit,aspect='auto')
    ax.set(yticks=range(len(z)),yticklabels=z.index,xticks=range(z.shape[1]),xticklabels=z.columns)
    ax.xaxis.tick_top()
    ax.tick_params(length=0,pad=5)
    ax.spines[:].set_visible(False)
    for i,row in enumerate(z.values):
        for j,v in enumerate(row):
            ax.text(j,i,f'{v:+.2f}' if abs(v)>=.005 else '0.00',ha='center',va='center',fontsize=9,color='white' if abs(v)>.85*limit else '#172C42')
ax=fig.add_subplot(grid[0,0])
genes='Mki67 Rpa1 Rad51 Parp1 Parp2 Xrcc1 Lig3 Tdp1 Pnkp Aptx'.split()
heat(ax,pd.read_csv(b/'10_targets.csv').pivot(index='gene',columns='state',values='logFC').loc[genes],1)
title(ax,'A','Lu-177 vs NC  ·  log₂ fold change')
ax=fig.add_subplot(grid[0,1])
terms=['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT','mmu03030 DNA replication','REACTOME_ACTIVATION_OF_ATR_IN_RESPONSE_TO_REPLICATION_STRESS','HALLMARK_DNA_REPAIR','mmu03410 Base excision repair','GOBP_BASE_EXCISION_REPAIR','SSBR','HR','DDR']
t=pd.read_csv(b/'11_GSEA.csv')
z=t.pivot(index='pathway',columns='state',values='logFC').loc[terms]
z.index=['E2F targets','G2/M checkpoint','DNA replication','ATR response','DNA repair','BER (KEGG)','BER (GO)','SSBR','HR','DDR']
heat(ax,z,1)
title(ax,'B','Signed enrichment scores')
curves=pd.read_csv(b/'11_S1_curves.csv')
for j,i in enumerate([3,5]):
    ax=fig.add_subplot(grid[1,j])
    for mode,col,lab in [('logFC',colors[1],'Raw'),('balanced',NPG[3],'Balanced')]:
        u=curves[(curves.pathway==terms[i])&(curves['mode']==mode)]
        xx=np.linspace(0,100,len(u))
        es=u.running.iloc[np.argmax(abs(u.running.values))]
        ax.plot(xx,u.running,color=col,lw=1.6,label=f'{lab}  {es:+.2f}')
        if mode=='logFC':
            ax.vlines(xx[u.hit],-.16,-.1,color='#52606e',lw=.55)
    ax.axhline(0,color='grey',lw=.6)
    ax.set(xlim=(0,100),ylim=(-.19,.8),xlabel='Lu-177 higher   ←   Gene rank (%)   →   NC higher',ylabel='Running ES')
    ax.legend(loc='upper right')
    title(ax,'CD'[j],['S1  ·  ATR response to replication stress','S1  ·  Base excision repair'][j])
q=pd.read_csv(c/'13_checks.csv').query("metric=='Q75'").set_index('group').loc[groups]
for i,cols in enumerate([['R_pct','T_pct','pct'],['balanced','conditional']]):
    ax=fig.add_subplot(grid[2,i])
    for j,g in enumerate(groups):
        bars=ax.bar(np.arange(len(cols))+(j-.5)*.36,q.loc[g,cols].astype(float),width=.34,color=colors[j],label=names[j])
        ax.bar_label(bars,fmt='%.2f',padding=3,fontsize=9)
    ax.set(xticks=range(len(cols)),xticklabels=[['SSBR high','Stress high','Both high'],['Observed','Expected']][i],ylabel='S1 cells (%)',ylim=(0,[45,14][i]))
    ax.legend(ncol=2,loc='upper center')
    title(ax,'EF'[i],['S1  ·  Scores above NC cutoffs','S1  ·  Balanced dual-high fraction'][i])
fig.suptitle('Mt1/Mt2-high tumor cells (S1) and comparator states',weight='bold',fontsize=14)
save(fig,'03_S1_repair')

# Confirm marker levels within libraries and repeat proportions with fixed state IDs.
refidx=pd.Index(pd.read_csv(o/'map.csv').cell)
feat=pd.Index(pd.read_csv(o/'genes.csv').gene)
genes2=list(dict.fromkeys(', '.join(markers).split(', ')))
assert refidx.is_unique and feat.is_unique and set(genes2)<=set(feat) and m.cell.isin(refidx).all()
expr=sparse.load_npz(o/'log.npz').tocsr()[:,feat.get_indexer(genes2)][refidx.get_indexer(m.cell)]
audit=m[['cell','state','group','cl']].copy()
audit[genes2]=expr.toarray()
audit=audit.merge(pd.read_csv(a/'cells.csv',usecols=['cell','phase']),on='cell',validate='1:1')
assert len(audit)==len(m) and audit.phase.notna().all()
levels=audit.groupby(['group','state'])[genes2].mean()
levels.to_csv(tables/'07_marker_means.csv')
audit['cycling']=audit.phase!='Other'
checks=[]
for subset,v in [('All',audit),('Without C0/C6',audit[~audit.cl.isin([0,6])])]:
    for g in groups:
        total=v[v.group==g]
        sub=total[total.state=='S1']
        checks.append([subset,g,len(total),len(sub),sub.cycling.sum(),100*len(sub)/len(total),100*sub.cycling.mean()])
out=pd.DataFrame(checks,columns=['subset','group','total','S1','cycling','share_pct','cycling_pct'])
out.to_csv(tables/'07_S1_sensitivity.csv',index=False)
fig,axes=plt.subplots(2,2,figsize=(10,7),layout='constrained')
for j,g in enumerate(groups):
    ax=axes[0,j]
    z=levels.loc[g,['Mt1','Mt2']].loc[states]
    ax.imshow(z,cmap='Blues',vmin=1.4,vmax=3.2,aspect='auto')
    ax.set(xticks=[0,1],xticklabels=z.columns,yticks=range(7),yticklabels=states)
    for i,row in enumerate(z.values):
        for k,x in enumerate(row):
            ax.text(k,i,f'{x:.2f}',ha='center',va='center',color='white' if x>2.45 else '#132F48')
    title(ax,'AB'[j],names[j]+'  ·  Mean log-normalized expression')
for j,col in enumerate(['share_pct','cycling_pct']):
    ax=axes[1,j]
    for k,g in enumerate(groups):
        bars=ax.bar(np.arange(2)+(k-.5)*.34,out[out.group==g][col],.34,label=names[k],color=colors[k])
        ax.bar_label(bars,fmt='%.2f',padding=3)
    ax.set(xticks=[0,1],xticklabels=['All tumor states','Without C0/C6'],ylim=(0,[45,76][j]),ylabel='Cells (%)')
    ax.legend(ncol=2,loc='upper center')
    title(ax,'CD'[j],['S1 share of tumor compartment','Cycling fraction within S1'][j])
save_path=d/'17_state_checks'
for ext in ['.pdf','.png']:
    fig.savefig(save_path.with_suffix(ext),dpi=350)
plt.close(fig)
print(out.to_string(index=False))
sources=[o/'Figures_NPG'/k for k in ['01_QC','02_PCA','03_clusters','04_markers']]+[o/'05_groups_labeled_merged_NPG',o/'06_composition_final_v1_NPG']+[a/k for k in ['09A_share','09B_cycle','09C_stem','09D_survival','09E_stress','09F_IFN','09G_profiles']]+[b/k for k in ['10A_expression','10B_genes','11A_pathways','11B_S1_GSEA','11C_S1_GO_KEGG']]+[c/'12_S1_joint',c/'13_S1_checks']
# Preserve vector labels from the four data-derived atlas PDFs.
atlas=fitz.open()
page=atlas.new_page(width=850,height=1030)
boxes=[(12,28,359,312),(370,28,838,312),(12,345,838,693),(12,725,838,1022)]
for key,src,box in zip('ABCD',sources[2:6],boxes):
    page.insert_text((box[0],box[1]-6),key,fontsize=17,fontname='hebo',color=(.08,.19,.29))
    with fitz.open(src.with_suffix('.pdf')) as pdf:
        page.show_pdf_page(fitz.Rect(box),pdf,0)
atlas.save(main/'01_Atlas.pdf',deflate=True)
page.get_pixmap(dpi=350).save(main/'01_Atlas.png')
atlas.close()
sources=sources[:2]+sources[6:]+[save_path]
book=fitz.open()
toc=[]
rows=[]
def record(file,source):
    rows.append([file.relative_to(root),source,hashlib.sha256(file.read_bytes()).hexdigest()])
for idx,src in enumerate([main/'01_Atlas',main/'02_Tumor_states',main/'03_S1_repair']+sources):
    target=src if idx<3 else sup/f'S{idx-2:02}_{src.name}'
    for ext in ['.pdf','.png']:
        dest=target.with_suffix(ext)
        if idx>=3:
            shutil.copyfile(src.with_suffix(ext),dest)
            assert src.with_suffix(ext).read_bytes()==dest.read_bytes()
        if ext=='.png':
            with Image.open(dest) as im:
                assert min(im.info['dpi'])>=299
        record(dest,src.relative_to(o) if idx>=3 else ['03,04,05,06','07,08,09B,09G','10,11,12,13'][idx])
    with fitz.open(target.with_suffix('.pdf')) as f:
        assert len(f)==1
        toc.append([1,target.name,len(book)+1])
        book.insert_pdf(f)
book.set_toc(toc)
book.save(root/'Figures.pdf',garbage=3,deflate=True)
book.close()
for folder,keys in [(o,'QC_summary 06_composition_final_v1'),(d,'07_states 07_markers 08_composition'),(a,'09A 09B 09B_percent 09F_detection 09G genes leave_one_out'),(b,'10_summary 10_S0 10_S1 10_S4 10_S5 10_S1_phase 10_targets 10_weights 11C_terms 11_drop_targets 11_top_GO_BP 11_top_Hallmark 11_top_KEGG 11_top_Reactome'),(c,'11B_gene_set_null 12_phase 13_checks 13_strata')]:
    for key in keys.split():
        src=folder/(key+'.csv')
        dest=tables/(('09_' if folder==a and not key.startswith('09') else '')+src.name)
        shutil.copyfile(src,dest)
        record(dest,src.relative_to(o))
terms.extend(["mmu03430 Mismatch repair","mmu03460 Fanconi anemia pathway","GOBP_DNA_REPLICATION","REACTOME_DNA_REPAIR","Replication stress","BER"])
for data,key in [(t[t.pathway.isin(terms)],'11_GSEA'),(pd.read_csv(c/'11B_four.csv'),'11B_four')]:
    dest=tables/(key+'_selected.csv')
    data.rename(columns={'logFC':'signed_ES'}).to_csv(dest,index=False)
    record(dest,key+'.csv')
for key in ['07_named_states','07_marker_means','07_S1_sensitivity']:
    record(tables/(key+'.csv'),'07_cells,07_states,log.npz,figure09/cells')
pd.DataFrame(rows,columns=['output','source','sha256']).to_csv(root/'Index.csv',index=False)
