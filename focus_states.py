"""Figures 10-11: descriptive within-state contrasts using the frozen Figure 07 labels."""
from plots import o, sp, groups, pd, np
import hashlib

d = o/'tumor_v1'
out = d/'figure10_11'
out.mkdir(exist_ok=True)
states = ['S0','S1','S4','S5']
m = pd.read_csv(d/'07_cells.csv',index_col='cell')
v = pd.read_csv(o/'cells_final_v1.csv',index_col='cell')
v = v[v.cell_type=='Tumor cells']
assert v.index.is_unique and len(v)==len(m)==23075
pd.testing.assert_frame_equal(v[['group','umi','cl']],m[['group','umi','cl']])
ref = pd.read_csv(d/'08_composition.csv',index_col=0)
pd.testing.assert_frame_equal(pd.crosstab(m.state,m.group)[groups],ref[groups],check_names=False)
f = pd.Index(pd.read_csv(o/'genes.csv').gene)
old = pd.read_csv(d/'09_genes.csv',index_col=0)
blocks = []
for g in groups:
    meta = pd.read_csv(o/(g+'.csv'))
    ix = pd.Index(g+'_'+meta.barcode)
    order = ix.get_indexer(m.index[m.group==g])
    assert ix.is_unique and min(order)>=0
    blocks.append(sp.load_npz(o/(g+'.npz')).T.tocsr()[order])
raw = sp.vstack(blocks,format='csr')
assert m.group.tolist()==sorted(m.group,key=groups.index)
assert np.array_equal(raw.sum(1).A1,m.umi)
assert f.is_unique and raw.shape==(len(m),len(f))
phase = pd.read_csv(d/'figure09'/'cells.csv',index_col='cell')
pd.testing.assert_frame_equal(m[['state','group','umi']],phase[['state','group','umi']])
m['phase'] = phase.phase
assert m.phase.notna().all()
def cpm(x):
    return 1e6*x/x.sum()
def fold(a,b):
    return np.log2((b+1)/(a+1))

rows,weights = [],[]
for k in states:
    sub = m[m.state==k].copy()
    a = pd.DataFrame(index=f)
    for g in groups:
        cells = sub[sub.group==g]
        x = raw[m.index.get_indexer(cells.index)]
        b = x.sum(0).A1.astype(float)
        a[g] = b
        a[g+'_cpm'] = cpm(b)
        a[g+'_det_pct'] = x.getnnz(0)*100/len(cells)
        rows.append([k,g,len(cells),b.sum(),cells.umi.median(),cells.genes.median()])
    a['logFC'] = fold(a.control_cpm,a.Lu177_cpm)
    np.testing.assert_allclose(a.logFC,old.loc[f,k],atol=1e-8)
    a['eligible'] = a.control+a.Lu177>=30
    pair = np.zeros((2,len(f)))
    sub['bin'] = pd.qcut(sub.umi,5,labels=False)
    total = 0
    for (s,phase,q),t in sub.groupby(['state','phase','bin']):
        w = t.group.value_counts().reindex(groups,fill_value=0).min()
        weights.append([k,s,phase,q,w])
        if w:
            total += w
            for i,g in enumerate(groups):
                pair[i] += w*cpm(raw[m.index.get_indexer(t.index[t.group==g])].sum(0).A1.astype(float))
    a['balanced'] = fold(*(pair/total))
    a['mean_cpm'] = (a.control_cpm+a.Lu177_cpm)/2
    a['screen'] = np.select([a.eligible & (a.logFC>=.5),a.eligible & (a.logFC<=-.5)],['up','down'],'other')
    a.sort_values('logFC',ascending=False).to_csv(out/('10_'+k+'.csv'))
    print(k,a.eligible.sum(),total)
pd.DataFrame(rows,columns=['contrast','group','cells','UMI','median_umi','median_genes']).to_csv(out/'10_counts.csv',index=False)
pd.DataFrame(weights,columns=['contrast','state','phase','bin','weight']).to_csv(out/'10_weights.csv',index=False)


from collections import defaultdict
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

cycle = sets['Hallmark','HALLMARK_E2F_TARGETS'] | sets['Hallmark','HALLMARK_G2M_CHECKPOINT']
results, summary, markers, sensitivity = [],[],[],[]
for k in states:
    a = pd.read_csv(out/('10_'+k+'.csv'),index_col=0).query('eligible')
    univ = set(a.index)
    hits = {key:set(a.index[a.screen==key]) for key in ['up','down']}
    summary.append([k,len(a),len(hits['up']),len(hits['down'])])
    a[a.screen!='other'].assign(state=k).to_csv(out/('10_'+k+'_screen.csv'))
    targets = 'Parp1 Parp2 Xrcc1 Lig3 Pnkp Aptx Tdp1 Apex1 Polb Ogg1 Rpa1 Chek1 Atr Clspn Rad51 Mki67 Top2a'.split()
    markers.append(a.reindex(targets).assign(state=k))
    ranks = {}
    for mode in ['logFC','balanced','noncycle']:
        vec = a[mode] if mode!='noncycle' else a.loc[~a.index.isin(cycle),'balanced']
        vec = vec.sort_values(ascending=False,kind='stable')
        ranks[mode] = dict(zip(vec.index,range(len(vec)))),vec.index.values,abs(vec.values)
    for (db,key),gs in sets.items():
        genes = univ & gs
        r = dict(state=k,db=db,pathway=key,size=len(gs),used=len(genes))
        if (5 if db=='Panel' else 15)<=len(genes)<=500 and len(genes)>=.5*len(gs):
            for mode in ranks:
                curr = genes-cycle if mode=='noncycle' else genes
                if mode=='noncycle':
                    r['remaining'] = len(curr)
                    if len(curr)<(5 if db=='Panel' else 10) or len(curr)<.25*len(gs):
                        continue
                es,lead = enrich(curr,mode)
                r[mode] = es
                r[mode+'_lead'] = ' '.join(lead)
            for side,selected in hits.items():
                overlap = genes & selected
                r[side+'_n'] = len(overlap)
                r[side+'_fold'] = len(overlap)*len(univ)/(len(genes)*len(selected))
                r[side+'_genes'] = ' '.join(sorted(overlap))
        results.append(r)
    if k=='S1':
        for key in ['HALLMARK_DNA_REPAIR','mmu03410 Base excision repair',
                    'REACTOME_ACTIVATION_OF_ATR_IN_RESPONSE_TO_REPLICATION_STRESS','HALLMARK_E2F_TARGETS']:
            gs = next(g for (_,n),g in sets.items() if n==key)
            for mode in ['logFC','balanced']:
                rank,ids,val = ranks[mode]
                hit = np.isin(ids,list(gs))
                curve = np.cumsum(hit*val/(val[hit].sum())-(~hit)/(~hit).sum())
                es = enrich(gs & univ,mode)[0]
                assert np.isclose(curve[np.argmax(abs(curve))],es)
                sensitivity.append(pd.DataFrame(dict(pathway=key,mode=mode,gene=ids,hit=hit,running=curve)))
t = pd.DataFrame(results)
t['rank_desc'] = t.groupby(['state','db']).logFC.rank(ascending=False,method='min')
t.to_csv(out/'11_GSEA.csv',index=False)
for db in ['GO_BP','KEGG']:
    t[(t.db==db)&t.logFC.notna()].to_csv(out/('11_'+db+'.csv'),index=False)
pd.concat(sensitivity).to_csv(out/'11_S1_curves.csv',index=False)
pd.concat(markers).to_csv(out/'10_targets.csv')
pd.DataFrame(summary,columns=['state','tested','up','down']).to_csv(out/'10_summary.csv',index=False)
print(summary)
print(t.groupby(['db','state']).logFC.count().unstack())

# S1 audit: drop both target genes from the gene universe and recalculate ES.
a = pd.read_csv(out/'10_S1.csv',index_col=0).query('eligible')
audit = []
for mode in ['logFC','balanced','noncycle']:
    vec = a[mode] if mode!='noncycle' else a.loc[~a.index.isin(cycle),'balanced']
    vec = vec.drop(['Parp1','Parp2'],errors='ignore').sort_values(ascending=False,kind='stable')
    ranks[mode] = dict(zip(vec.index,range(len(vec)))),vec.index.values,abs(vec.values)
    for (db,key),gs in sets.items():
        if key not in ['HALLMARK_DNA_REPAIR','GOBP_BASE_EXCISION_REPAIR','mmu03410 Base excision repair','SSBR','BER']:
            continue
        genes = gs & set(vec.index)
        es = enrich(genes,mode)[0] if len(genes)>=5 else np.nan
        audit.append([key,mode,len(genes),es])
pd.DataFrame(audit,columns=['pathway','mode','remaining','ES_without_Parp1_2']).to_csv(out/'11_drop_targets.csv',index=False)
phase_rows = []
for phase,sub in m[m.state=='S1'].groupby('phase'):
    pair = []
    for g in groups:
        cells = sub[sub.group==g]
        pair.append(cpm(raw[m.index.get_indexer(cells.index)].sum(0).A1.astype(float)))
    for gene in targets:
        j = f.get_loc(gene)
        phase_rows.append([phase,gene,pair[0][j],pair[1][j],fold(pair[0][j],pair[1][j])])
pd.DataFrame(phase_rows,columns=['phase','gene','nc_cpm','lu_cpm','logFC']).to_csv(out/'10_S1_phase.csv',index=False)
for db in ['Hallmark','GO_BP','KEGG','Reactome']:
    sub = t[(t.db==db)&t.logFC.notna()]
    tops = []
    for col in ['logFC','up_fold','down_fold']:
        tmp = sub if col=='logFC' else sub[sub[col.split('_')[0]+'_n']>=5]
        tops.append(tmp.sort_values(col,ascending=False).groupby('state').head(10).assign(metric=col))
    pd.concat(tops).sort_values(['state','metric']).to_csv(out/('11_top_'+db+'.csv'),index=False)
