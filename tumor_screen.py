"""Descriptive weighted GSEA running sums, no null distribution or group tests."""
from plots import o, pd, np
import hashlib, subprocess
from collections import defaultdict

d = o/'tumor_v1'
base = 'https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Mm/'
sources = []
def data(file,url):
    p = d/file
    if not p.exists():
        subprocess.run(['curl','-fsSL','--retry','2',url,'-o',str(p)+'.part'],check=True)
        (d/(file+'.part')).replace(p)
    b = p.read_bytes()
    assert b.endswith(b'\n'), file
    sources.append((file,url,hashlib.sha256(b).hexdigest()))
    return [s.split('\t') for s in b.decode().splitlines()]

sets = {}
for kind,key in [('Hallmark','mh.all'),('Reactome','m2.cp.reactome'),('GO_BP','m5.go.bp')]:
    file = key+'.v2025.1.Mm.symbols.gmt'
    for name,url,*members in data(file,base+file):
        sets[kind,name] = set(members)
url = 'https://rest.kegg.jp/'
paths = dict(data('pathways.txt',url+'list/pathway/mmu'))
symbols = {r[0]:r[-1].split(';')[0].split(',')[0] for r in data('mmu.txt',url+'list/mmu') if ';' in r[-1]}
kg = defaultdict(set)
for gene,path in data('links.txt',url+'link/pathway/mmu'):
    if gene in symbols:
        kg[path[5:]].add(symbols[gene])
for k,genes in kg.items():
    if k in paths:
        sets['KEGG',k+' '+paths[k].split(' - Mus musculus')[0]] = genes
pd.DataFrame(sources,columns=['file','url','sha256']).to_csv(d/'sources.csv',index=False)
# Hypothesis panels kept separate from the global databases.
panel = {
'DDR':'Atm Atr Chek1 Chek2 Trp53 Cdkn1a Mdm2 Gadd45a Ddb2 Sesn1 Btg2 Rrm2b H2ax Mdc1 Trp53bp1',
'SSBR':'Parp1 Parp2 Xrcc1 Lig3 Pnkp Aptx Tdp1',
'BER':'Apex1 Polb Ogg1 Ung Mpg Neil1 Neil2 Nthl1 Smug1 Mutyh Tdg Lig3 Xrcc1',
'Replication stress':'Atr Atrip Chek1 Clspn Rpa1 Rpa2 Rpa3 Timeless Tipin Hus1 Rad17',
'HR':'Brca1 Brca2 Rad51 Palb2 Rad51ap1 Rad51c Rad51d Brip1 Bard1 Rad54l Rad52 Blm',
'NHEJ':'Xrcc5 Xrcc6 Prkdc Xrcc4 Lig4 Nhej1 Dclre1c',
'NER':'Xpa Xpc Ercc1 Ercc2 Ercc3 Ercc4 Ercc5 Ercc6 Ercc8 Ddb1 Ddb2 Rad23b',
'MMR':'Msh2 Msh3 Msh6 Mlh1 Mlh3 Pms1 Pms2 Exo1',
'DNA replication':'Pcna Mcm2 Mcm3 Mcm4 Mcm5 Mcm6 Mcm7 Rfc1 Pold1 Pole Cdc45 Gins2',
'Proliferation':'Mki67 Top2a Birc5 Cenpf Ube2c Ccnb1 Cdk1 Aurkb Cdc20 Tpx2 Cenpa',
'Apoptosis':'Bax Bbc3 Pmaip1 Casp3 Casp9 Bak1 Apaf1 Bid Bcl2l11 Casp8 Fas'}
for key,v in panel.items():
    sets['Panel',key] = set(v.split())
a = pd.read_csv(d/'09_genes.csv',index_col=0)
rows = [(k,g,g in a.index) for k,v in panel.items() for g in v.split()]
pd.DataFrame(rows,columns=['module','gene','mapped']).join(a,on='gene').to_csv(d/'10_panels.csv',index=False)
a = a[a.eligible]
cols = ['logFC','core','matched']
ranks = {}
for c in cols:
    order = a[c].sort_values(ascending=False)
    ranks[c] = (dict(zip(order.index,range(len(order)))),order.index.values,abs(order.values))
def enrich(genes,col):
    rank,ids,values = ranks[col]
    j = np.sort([rank[g] for g in genes])
    w = values[j]
    hit = np.cumsum(w)/w.sum()
    miss = (j-np.arange(len(j)))/(len(ids)-len(j))
    plus = hit-miss
    minus = np.r_[0,hit[:-1]]-miss
    if plus.max()>=-minus.min():
        return plus.max(),ids[j[:plus.argmax()+1]]
    return minus.min(),ids[j[minus.argmin():]][::-1]
results = []
universe = set(a.index)
for (db,key),gs in sets.items():
    genes = gs & universe
    row = dict(db=db,pathway=key,size=len(gs),used=len(genes),excluded=' '.join(sorted(gs-genes)) if db=='Panel' else '')
    if (5 if db=='Panel' else 15)<=len(genes)<=500:
        for col in cols:
            es,lead = enrich(genes,col)
            row['ES_'+col] = es
            row['leading_'+col] = ' '.join(lead)
        if db in ['Panel','Hallmark']:
            for col in cols:
                v = a.loc[sorted(genes),col]
                row['median_'+col] = v.median()
                row['positive_'+col] = (v>0).sum()
    results.append(row)
t = pd.DataFrame(results).sort_values(['db','ES_logFC'],ascending=[True,False])
t.to_csv(d/'10_pathways.csv',index=False)
print(t.groupby('db').ES_logFC.agg(['size','count']))
print(t[t.db=='Panel'][['pathway','used','ES_logFC','ES_core','ES_matched','median_matched','positive_matched']].round(3).to_string(index=False))
# Sensitivity only: remove Hallmark cycling genes from both hits and background.
cycle = sets['Hallmark','HALLMARK_E2F_TARGETS'] | sets['Hallmark','HALLMARK_G2M_CHECKPOINT']
a = a[~a.index.isin(cycle)]
for c in cols:
    order = a[c].sort_values(ascending=False)
    ranks[c] = (dict(zip(order.index,range(len(order)))),order.index.values,abs(order.values))
sensitivity = []
for (db,key),gs in sets.items():
    if db=='Panel' or key in ['HALLMARK_DNA_REPAIR','mmu03410 Base excision repair'] or 'ACTIVATION_OF_ATR' in key:
        genes = gs & set(a.index)
        vals = [enrich(genes,c)[0] if len(genes)>=5 else np.nan for c in cols]
        sensitivity.append([key,len(genes),*vals,' '.join(sorted(gs & universe & cycle))])
pd.DataFrame(sensitivity,columns=['pathway','retained',*cols,'removed']).to_csv(d/'10_cycle_exclusion.csv',index=False)
