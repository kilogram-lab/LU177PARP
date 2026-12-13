"""Show the same eight contrasts on both figures. Grey cells fail coverage filters."""
from plots import o, pd, np, plt, div
import fitz
from PIL import Image

d = o/'tumor_v1'/'by_state'
states = ['All']+['S'+str(i) for i in range(7)]
a = {k:pd.read_csv(d/('09_'+k+'.csv'),index_col=0) for k in states}
genes = 'Parp1 Parp2 Xrcc1 Lig3 Pnkp Aptx Tdp1 Apex1 Polb Ogg1 Atr Chek1 Rpa1 Rpa2 Clspn Rad51 Brca1 Mki67 Top2a'.split()
figures = []
cmap = div.copy()
cmap.set_bad('#EEF1F4')
def draw(z,key,title,scale,seps,footer):
    fig,ax = plt.subplots(figsize=(12,10.2))
    fig.subplots_adjust(left=.266,right=.975,top=.855,bottom=.119)
    ax.imshow(z.values,aspect='auto',cmap=cmap,vmin=-scale,vmax=scale)
    ax.set_xticks(range(8),states,weight='bold')
    ax.set_yticks(range(len(z)),z.index,fontsize=13)
    ax.tick_params(length=0,pad=9)
    ax.xaxis.tick_top()
    ax.spines[:].set_visible(False)
    ax.axvline(.5,color='white',lw=3)
    for i in seps:
        ax.axhline(i-.5,color='white',lw=3)
    for i,row in enumerate(z.values):
        for j,v in enumerate(row):
            label = '–' if np.isnan(v) else ('0.00' if abs(v)<.005 else f'{v:+.2f}')
            ax.text(j,i,label,ha='center',va='center',fontsize=12.5,
                    color='#768292' if np.isnan(v) else ('white' if abs(v)>.92*scale else '#142739'))
    fig.text(.04,.953,title,fontsize=22,weight='bold',va='center')
    fig.text(.04,.915,'Lu-177 vs NC    /    All tumor cells and within each state',fontsize=15)
    fig.text(.04,.067,footer,fontsize=12.5)
    fig.text(.04,.033,'Red favors Lu-177. Blue favors NC. Dashes indicate insufficient coverage. S6 has low UMI counts.',fontsize=12)
    for ext in ['pdf','png']:
        fig.savefig(d/(key+'.'+ext),dpi=350)
    plt.close(fig)
    with fitz.open(d/(key+'.pdf')) as doc:
        page = doc[0]
        assert all(s in page.get_text() for s in states)
        assert all(page.rect.contains(fitz.Rect(*w[:4])) for w in page.get_text('words'))
    with Image.open(d/(key+'.png')) as im:
        assert min(im.info['dpi'])>349
    figures.append(key)

for mode in ['logFC','balanced']:
    suffix = '' if mode=='logFC' else '_balanced'
    extra = '' if not suffix else '   ·   Balanced'
    frame = pd.DataFrame({k:v[mode].where(v.eligible) for k,v in a.items()})
    frame.to_csv(d/('09_genome'+suffix+'.csv'))
    z = frame.loc[genes]
    z.to_csv(d/('09_selected'+suffix+'.csv'))
    draw(z,'09_state_expression'+suffix,'Repair and replication genes'+extra,1.15,[7,10,15,17],
         'Values are log₂ fold changes. Genes require at least 30 pooled UMIs in the indicated comparison.')
    z = pd.read_csv(d/('10_'+mode+'_ES.csv'),index_col=0)
    z.index = ['E2F targets · Hallmark','G2/M · Hallmark','DNA repair · Hallmark','DNA repair · Reactome',
               'ATR response · Reactome','BER · KEGG','BER · GO','DNA replication','Replication stress',
               'SSBR','BER','HR','NHEJ','MMR','NER','DDR','Apoptosis','Proliferation']
    draw(z,'10_state_pathways'+suffix,'Pathway enrichment'+extra,1,[2,7,11,16],
         'Signed enrichment scores (ES). Rows 1–7 use public gene sets. The remaining rows use study panels.')
with fitz.open() as pdf:
    for key in figures:
        with fitz.open(d/(key+'.pdf')) as part:
            pdf.insert_pdf(part)
    pdf.save(d/'09-10_state_comparisons.pdf')
