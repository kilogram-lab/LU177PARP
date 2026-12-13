"""Export the approved eight-class annotation in the existing matrix row order."""
from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parents[1] / '03result'
labels = {
    'Tumor cells': [0, 1, 2, 3, 6, 7],
    'T/NK': [4, 8, 12],
    'TAM': [5],
    'Neutrophil cells': [9],
    'Fibroblasts': [10],
    'Endothelial cells': [11],
    'Basal epithelial cells': [13],
    'Skeletal muscle cells': [14],
}
m = pd.read_csv(root / 'cells.csv', index_col='cell', float_precision='round_trip')
ref = pd.read_csv(root / 'map.csv', index_col='cell', float_precision='round_trip')
cols = ['group', 'cl', 'u', 'v']
pd.testing.assert_frame_equal(m[cols], ref[cols])
assert m.index.is_unique and len(m) == 32812
m = m.rename(columns={'type': 'type_original'})
m['cell_type'] = m.cl.map({c: k for k, clusters in labels.items() for c in clusters})
assert m.cell_type.notna().all()
assert set(m.loc[m.type_original == 'Mixed lymphoid', 'cell_type']) == {'T/NK'}
assert set(m.loc[m.type_original == 'Mixed granulocyte', 'cell_type']) == {'Neutrophil cells'}
expected = pd.read_csv(root / '05_groups_merged_counts.csv', index_col='group')
counts = pd.crosstab(m.group, m.cell_type).loc[expected.index, list(labels)]
pd.testing.assert_frame_equal(counts.rename_axis(None, axis=1), expected)
out = root / 'cells_final_v1.csv'
m.to_csv(out)
saved = pd.read_csv(out, index_col='cell', float_precision='round_trip')
pd.testing.assert_frame_equal(saved, m)
print(counts.to_string())
