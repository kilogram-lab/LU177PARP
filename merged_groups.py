"""Label the frozen joint UMAP without changing assignments or fitting an embedding."""
from plots import o, plt, pd, groups, names, Line2D, cell_colors
import fitz
from PIL import Image

# Text anchors are in the original joint coordinate system. Leader endpoints
# snap to observed cells near each group-specific median.
labels = {
    'Tumor-like epithelial': ('Tumor cells', '#3776AD', None),
    'Unresolved ECM / epithelial': ('ECM/Epi?', '#92B8C8', None),
    'T / NK': ('T/NK', '#008673', None),
    'TAM-rich myeloid': ('TAM', '#BF5F28', None),
    'Neutrophil-like': ('Neutrophil cells', '#D52F58', (13.25, -4.15)),
    'Fibroblast / stroma': ('Fibroblasts', '#A97FB4', (6.1, 10.85)),
    'Endothelial': ('Endothelial cells', '#7D9132', (1.4, 12.55)),
    'Basal epithelial': ('Basal epithelial cells', '#D9A327', (-3.9, 8.1)),
    'Skeletal muscle': ('Skeletal muscle cells', '#583987', (-4.05, 12.55)),
    'Mixed lymphoid': ('Mix-L', '#777777', (8.05, 4.4)),
    'Mixed granulocyte': ('Mix-G', '#AB9489', (8.6, -1.35)),
}
m = pd.read_csv(o/'cells.csv', index_col='cell')
ref = pd.read_csv(o/'map.csv', index_col='cell')
pd.testing.assert_frame_equal(m[['group','cl','u','v']], ref[['group','cl','u','v']])
assert m.index.is_unique and set(labels) == set(m.type)
for row in pd.read_csv(o/'composition.csv').itertuples():
    assert ((m.group == row.group) & (m.type == row.type)).sum() == row.n

# Merge only the display classes, preserving the upstream annotations.
display_map = {
    'Unresolved ECM / epithelial': 'Tumor-like epithelial',
    'Mixed lymphoid': 'T / NK',
    'Mixed granulocyte': 'Neutrophil-like',
}
for source in display_map:
    labels.pop(source)
m['type'] = m.type.replace(display_map)
assert set(m.type) == set(labels)
counts = pd.crosstab(m.group, m.type).reindex(index=groups, columns=list(labels))
counts.columns = [labels[k][0] for k in counts.columns]
assert counts.sum(axis=1).eq(m.groupby('group').size().reindex(groups)).all()
counts.to_csv(o/'05_groups_merged_counts.csv')

def draw(palette, stem):
    fig, axes = plt.subplots(1, 2, figsize=(20, 9.3), sharex=True, sharey=True)
    fig.subplots_adjust(left=.065, right=.985, top=.91, bottom=.205, wspace=.075)
    for ax, g, title in zip(axes, groups, names):
        t = m[m.group == g].sample(frac=1, random_state=177)
        ax.scatter(t.u, t.v, s=3, linewidths=0, c=t.type.map(palette), rasterized=True)
        ax.set(xlim=(-7.2,16.4), ylim=(-9.2,13.35), xlabel='UMAP 1',
               xticks=[-5,0,5,10,15], yticks=[-8,-4,0,4,8,12])
        ax.set_title(f'{title}   (n = {len(t):,})', fontsize=19, weight='bold')
        for kind, part in t.groupby('type'):
            short, _, loc = labels[kind]
            uv = part[['u','v']]
            pt = uv.loc[((uv-uv.median())**2).sum(axis=1).idxmin()].values
            arrow = None if loc is None else dict(arrowstyle='-',color='#52606E',
                                                  lw=1,shrinkA=3,shrinkB=1)
            ax.annotate(short, xy=pt, xytext=pt if loc is None else loc,
                        fontsize=13, fontweight='bold', ha='center', va='center',
                        color='#162B3B', arrowprops=arrow,
                        bbox=dict(boxstyle='round,pad=.16',fc='white',alpha=.93,ec='none'))
    axes[0].set_ylabel('UMAP 2')
    handles = [Line2D([],[],marker='o',ms=10,ls='',color=palette[k],
                      label=labels[k][0]) for k in labels]
    fig.legend(handles=handles,ncol=4,loc='lower center',bbox_to_anchor=(.52,.015),
               columnspacing=1.7,handletextpad=.35,fontsize=14)
    for ext in ['pdf','png']:
        path = o/(stem+'.'+ext)
        fig.savefig(path,dpi=350,bbox_inches='tight',pad_inches=.16)
    plt.close(fig)
    with fitz.open(o/(stem+'.pdf')) as doc:
        lines = doc[0].get_text().splitlines()
        for short,_,_ in labels.values():
            assert lines.count(short)==(2 if short=='Skeletal muscle cells' else 3), short
    with Image.open(o/(stem+'.png')) as img:
        print(stem,img.size,img.info['dpi'])
        img.verify()

draw({k:v[1] for k,v in labels.items()},'05_groups_labeled_merged')
draw(cell_colors,'05_groups_labeled_merged_NPG')
