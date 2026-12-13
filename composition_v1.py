"""Figure 06 using the final v1 annotation and Figure 05 palettes."""
from plots import o, plt, pd, groups, names, cell_colors
import fitz
from PIL import Image

stem = '06_composition_final_v1'
keys = ['Tumor-like epithelial', 'T / NK', 'TAM-rich myeloid', 'Neutrophil-like',
        'Fibroblast / stroma', 'Endothelial', 'Basal epithelial', 'Skeletal muscle']
labels = ['Tumor cells', 'T/NK', 'TAM', 'Neutrophil cells', 'Fibroblasts',
          'Endothelial cells', 'Basal epithelial cells', 'Skeletal muscle cells']
palettes = {'': '#3776AD #008673 #BF5F28 #D52F58 #A97FB4 #7D9132 #D9A327 #583987'.split(),
            '_NPG': [cell_colors[k] for k in keys]}

m = pd.read_csv(o/'cells_final_v1.csv', usecols=['cell', 'group', 'cell_type'])
assert m.cell.is_unique and not m.isna().any().any()
counts = pd.crosstab(m.group, m.cell_type).reindex(index=groups, columns=labels, fill_value=0)
assert counts.values.sum() == len(m) == 32812
pd.testing.assert_frame_equal(counts, pd.read_csv(o/'05_groups_merged_counts.csv', index_col=0),
                              check_names=False)
totals = counts.sum(axis=1)
pct = counts.div(totals, axis=0) * 100
assert (pct.sum(axis=1) - 100).abs().max() < 1e-8
rows = [(g, name, label, counts.loc[g, label], totals[g], pct.loc[g, label])
        for g, name in zip(groups, names) for label in labels]
pd.DataFrame(rows, columns=['group', 'panel', 'cell_type', 'n', 'total_qc_pass', 'percent']
             ).to_csv(o/(stem+'.csv'), index=False, float_format='%.8f')

for suffix, palette in palettes.items():
    fig, axes = plt.subplots(1, 2, figsize=(16, 6.2), sharey=True, layout='constrained')
    for ax, g, name in zip(axes, groups, names):
        ax.set_axisbelow(True)
        ax.grid(axis='x', color='#E6EBF0', linewidth=.7)
        ax.barh(labels, pct.loc[g], color=palette, height=.58)
        for i, value in enumerate(pct.loc[g]):
            ax.text(value + 1, i, f'{value:.2f}%', va='center', fontsize=14)
        ax.set(xlim=(0, 90), xticks=range(0, 81, 20), xlabel='Share of all QC-passing cells (%)')
        ax.tick_params(axis='y', length=0, pad=10)
        ax.set_title(f'{name}   (n = {totals[g]:,})', weight='semibold')
        ax.margins(y=.04)
    axes[0].invert_yaxis()
    for ext in ('pdf', 'png'):
        fig.savefig(o/(stem+suffix+'.'+ext), dpi=350, bbox_inches='tight', pad_inches=.16)
    plt.close(fig)
    with fitz.open(o/(stem+suffix+'.pdf')) as doc:
        text = doc[0].get_text()
        assert all(label in text for label in labels)
        assert all(f'{v:.2f}%' in text for v in pct.values.flat)
    with Image.open(o/(stem+suffix+'.png')) as im:
        assert min(im.info['dpi']) > 349
        print(im.size)
