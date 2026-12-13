"""Use the archived Figure 10 gene sets, including local KEGG snapshots."""
from plots import pd,np,o
from collections import defaultdict
import hashlib

d = o/'tumor_v1'
out = d/'by_state'
states = ['All']+['S'+str(i) for i in range(7)]
sources = pd.read_csv(d/'sources.csv').set_index('file')
def data(file):
    b = (d/file).read_bytes()
    assert hashlib.sha256(b).hexdigest()==sources.loc[file,'sha256']
    return [s.split('\t') for s in b.decode().splitlines()]

sets = {}
for kind,key in [('Hallmark','mh.all'),('Reactome','m2.cp.reactome'),('GO_BP','m5.go.bp')]:
    file = key+'.v2025.1.Mm.symbols.gmt'
    for name,url,*members in data(file):
        sets[kind,name] = set(members)
url = 'https://rest.kegg.jp/'
paths = dict(data('pathways.txt'))
symbols = {r[0]:r[-1].split(';')[0].split(',')[0] for r in data('mmu.txt') if ';' in r[-1]}
kg = defaultdict(set)
for gene,path in data('links.txt'):
    if gene in symbols:
        kg[path[5:]].add(symbols[gene])
for k,genes in kg.items():
    if k in paths:
        sets['KEGG',k+' '+paths[k].split(' - Mus musculus')[0]] = genes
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

rows = []
for state in states:
    a = pd.read_csv(out/('09_'+state+'.csv'),index_col=0).query('eligible')
    universe = set(a.index)
    ranks = {}
    for c in ['logFC','balanced']:
        order = a[c].sort_values(ascending=False)
        ranks[c] = (dict(zip(order.index,range(len(order)))),order.index.values,abs(order.values))
    for (db,name),gs in sets.items():
        genes = gs & universe
        row = dict(state=state,db=db,pathway=name,size=len(gs),used=len(genes))
        if (5 if db=='Panel' else 15)<=len(genes)<=500 and len(genes)>=.5*len(gs):
            for col in ranks:
                es,lead = enrich(genes,col)
                row[col+'_ES'] = es
                row[col+'_leading'] = ' '.join(lead)
                if db in ['Panel','Hallmark']:
                    vals = a.loc[sorted(genes),col]
                    row[col+'_median'] = vals.median()
                    row[col+'_positive'] = (vals>0).sum()
        rows.append(row)
t = pd.DataFrame(rows)
t.to_csv(out/'10_all_sets.csv',index=False)
keys = ['HALLMARK_E2F_TARGETS','HALLMARK_G2M_CHECKPOINT','HALLMARK_DNA_REPAIR',
        'REACTOME_DNA_REPAIR','REACTOME_ACTIVATION_OF_ATR_IN_RESPONSE_TO_REPLICATION_STRESS',
        'mmu03410 Base excision repair','GOBP_BASE_EXCISION_REPAIR','DNA replication','Replication stress',
        'SSBR','BER','HR','NHEJ','MMR','NER','DDR','Apoptosis','Proliferation']
for c in ['logFC_ES','balanced_ES','used']:
    z = t[t.pathway.isin(keys)].pivot(index='pathway',columns='state',values=c).loc[keys,states]
    z.to_csv(out/('10_'+c+'.csv'))
print(t.groupby('state').logFC_ES.count())
