"""Second line of evidence and the damage count for AGG in arthropods.
(1) tRNA genes, never used in the call: anticodon of tRNA-Lys (CTT or TTT) and of the AGN tRNA-Ser (GCT or TCT).
(2) What the deposited proteins show at AGG, codon by codon."""
import pickle, re, collections as C
D = 'F:/GenomeHunt/data/'; rows = {z['acc']: z for z in pickle.load(open(D + 'arth/agg.pkl', 'rb'))}; R = [r for r in pickle.load(open(D + 'mito.pkl', 'rb')) if r['acc'] in rows]
def anti(t, opts, lo, hi):
    """anticodon by the record's own qualifier, else by the seven-base loop pattern"""
    q = re.search(r'seq:([a-z]{3})', t['anticodon'] or ''); s = (t['seq'] or '').upper(); m = [x[1] for x in re.finditer(r'(?=[CT]T(' + '|'.join(opts) + r')[AG])', s) if lo <= x.start() + 2 <= hi]
    return (q[1].upper() if q else None), (m[0] if len(set(m)) == 1 else None)
lys = C.defaultdict(C.Counter); ser = C.defaultdict(C.Counter); agree = C.Counter(); out = []; exc = C.Counter(); tot = C.defaultdict(C.Counter); odd = C.Counter()
for r in R:
    z = rows[r['acc']]; v = z['v']; kl = se = None
    for t in r['trna']:
        p = t.get('product') or ''
        if p.startswith('tRNA-Lys'):
            q, m = anti(t, ('CTT', 'TTT'), 24, 38); agree['lys', q == m if q and m else 'na'] += 1; kl = m or q
        elif p.startswith('tRNA-Ser'):
            q, m = anti(t, ('GCT', 'TCT'), 17, 36); 
            if q in ('GCT', 'TCT') or (q is None and m and 'TGA' not in t['gene'].upper()): agree['ser', q == m if q and m else 'na'] += 1; se = q or m
    lys[v][kl] += 1; ser[v][se] += 1
    c = C.Counter(); np_ = npw = 0; bad = 0
    for x in r['cds']:
        s = x['seq'] or ''; a = x['aa'] or ''; k = int(x['cs'] or 1) - 1; s = s[k:].upper(); w = 0; mm = 0; loc = C.Counter()
        if not a: continue
        np_ += 1
        for i, aa in enumerate(a):
            cd = s[3 * i:3 * i + 3]
            if cd == 'AGG': loc[aa] += 1
        c += loc; npw += loc['S'] > 0
        if 'agg' in str(x['exc']).lower() or 'Lys' in str(x['exc']): exc[v] += 1
    out.append(dict(acc=r['acc'], org=r['org'], v=v, grp=z['grp'], fam=z['fam'], agg=dict(c), prot=np_, wrong=npw, lys=kl, ser=se, n=z['n'], s=z['s'], ck=z['consK'], cs=z['consS'], len=r['len']))
    tot[v].update(rec=1, prot=np_, protS=npw, S=c['S'], K=c['K'], other=sum(c.values()) - c['S'] - c['K']); 
print('anticodon readings: record label against sequence pattern', dict(agree))
print('tRNA-Lys anticodon by verdict:'); [print('   AGG =', v, dict(lys[v])) for v in 'KS?-']
print('tRNA-Ser(AGN) anticodon by verdict:'); [print('   AGG =', v, dict(ser[v])) for v in 'KS?-']
print('deposited proteins at AGG:'); [print('   verdict', v, dict(tot[v])) for v in 'KS?-']; print('records with a Lys exception', dict(exc))
K = [o for o in out if o['v'] == 'K']; print('Lys genomes whose records already show some AGG as Lys', [(o['acc'], o['org'], o['agg']) for o in K if o['agg'].get('K', 0) > 0][:12]); print('Lys genomes with anticodon TTT', [(o['acc'], o['org'], o['grp'], o['n'], round(o['s']), o['ck'], o['cs']) for o in K if o['lys'] == 'TTT'][:25])
print('known species:', [(o['org'], o['v'], o['agg']) for o in out if o['org'] in ('Periplaneta americana', 'Blattella germanica', 'Locusta migratoria', 'Schistocerca gregaria', 'Schistocerca americana', 'Bombus terrestris', 'Apis mellifera', 'Tribolium castaneum', 'Limulus polyphemus', 'Acyrthosiphon pisum', 'Nilaparvata lugens', 'Triatoma dimidiata', 'Triatoma infestans', 'Rhodnius prolixus', 'Penaeus monodon', 'Halyomorpha halys', 'Cimex lectularius', 'Reticulitermes flavipes', 'Coptotermes formosanus', 'Macrotermes natalensis', 'Diaphorina citri', 'Bemisia tabaci')])
pickle.dump(out, open(D + 'arth/check.pkl', 'wb'))
