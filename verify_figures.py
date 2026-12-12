"""Verify the numbered PDF/PNG pairs, label bounds and group denominators."""
from theme import *
from PIL import Image
import fitz
import numpy as np
expected={filename(k)+'.'+ext for k in order for ext in ['png','pdf']}
actual={p.name for p in figdir.iterdir() if p.is_file()}
assert actual==expected,(expected-actual,actual-expected)
o=figdir.parent
s=pd.read_csv(o/'composition.csv')
assert set(s.type)==set(cell_colors) and np.allclose(s.groupby('group').percent.sum(),100)
a=pd.read_csv(o/'LCN2/sources.csv')
assert np.allclose(a.groupby(['group','gene']).share.sum(),100)
rows=[]
for k in order:
    name=filename(k)
    with fitz.open(figdir/(name+'.pdf')) as doc, Image.open(figdir/(name+'.png')) as im:
        assert len(doc)==1 and min(im.info['dpi'])>=349
        page=doc[0]
        words=page.get_text('words')
        assert len(words)>2 and all(page.rect.contains(fitz.Rect(*w[:4])) for w in words),name
        assert abs(page.rect.width/72*350-im.width)<3
        if k=='composition':
            assert all(f'{v:.2f}%' in page.get_text() for v in s.percent)
            assert all(k in page.get_text() for k in s.type)
        rows.append(dict(figure=name,width=im.width,height=im.height,dpi=round(im.info['dpi'][0]),words=len(words)))
        im.verify()
pd.DataFrame(rows).to_csv(o/'LCN2/figure_manifest.csv',index=False)
print(len(rows),'verified figure pairs')

with fitz.open() as book:
    for i,k in enumerate(order,1):
        with fitz.open(figdir/(filename(k)+'.pdf')) as src:
            book.insert_pdf(src)
    book.set_toc([[1,filename(k).replace('_',' '),i] for i,k in enumerate(order,1)])
    book.save(o/'LCN2'/'LU177PARP_Atlas.pdf',garbage=4,deflate=True)
