"""Second version of the tRNA evidence: anticodons read from the sequence only, never from the record's label (some labels are wrong), with the looser loop CCxCTAA allowed.
Writes arth/tiers.pkl again with lys, ser2, tier."""
import pickle, re, collections as C
D = 'F:/GenomeHunt/data/'; o = pickle.load(open(D + 'arth/check.pkl', 'rb')); R = {r['acc']: r for r in pickle.load(open(D + 'mito.pkl', 'rb')) if 'Arthropoda' in r['tax']}; rc = str.maketrans('ACGTN', 'TGCAN')
def find(seqs, pats, lo, hi):
    """first pattern, strictest first, that gives one single answer over all candidate genes"""
    for p, l, h in pats:
        m = {x[1] for s in seqs for x in re.finditer(p, s) if lo - l <= x.start() <= hi + h}
        if len(m) == 1: return m.pop()
        if len(m) > 1: return 'both'
    return None
SER = [(r'(?=[CT]T([GT]CT)AA)', 0, 0), (r'(?=[ACT][CT]([GT]CT)A[AG])', 0, 0), (r'(?=[ACT][CT]([GT]CT)A[AGC])', 1, 3)]; LYS = [(r'(?=[CT]T([CT]TT)[AG])', 0, 0), (r'(?=[ACT][CT]([CT]TT)[AG])', 2, 3)]
def read(acc):
    S = []; L = []; lab = C.Counter()
    for t in R[acc]['trna']:
        p = ((t.get('product') or '') + ' ' + (t.get('gene') or '')).lower(); s = (t['seq'] or '').upper()
        if 'lys' in p or 'trnk' in p: L.append(s)
        elif 'ser' in p or 'trns' in p:
            if re.search(r'[CT][TC]TGA[AG]', s[24:42]) and not re.search(r'[CT]T[GT]CTAA', s[13:32]): continue      # the UCN gene
            S.append(s); q = re.search(r'seq:([a-z]{3})', t['anticodon'] or ''); lab[q[1].upper() if q else None] += 1
    a = find(S, SER, 13, 27); a = a or find([s.translate(rc)[::-1] for s in S], SER[:1], 13, 27); return find(L, LYS, 22, 34), a, lab, len(L), len(S)
n = C.Counter(); tab = C.defaultdict(C.Counter); wronglab = []; ch = C.Counter()
for x in o:
    k, s, lab, nl, ns = read(x['acc']); ch[(x['v'], x.get('ser'), s)] += 1; x['lys'], x['ser2'] = k, s; tab[x['v']][(k, s)] += 1
    if s in ('GCT', 'TCT') and any(q in ('GCT', 'TCT') and q != s for q in lab): wronglab.append((x['acc'], x['org'], x['v'], s, dict(lab)))
    if x['v'] == 'K':
        bad = k == 'TTT' or s == 'TCT'; x['tier'] = 'conflict' if bad else 'A' if (k, s) == ('CTT', 'GCT') else 'B'; n[x['tier']] += 1
for v in 'KS?-': print(v, dict(tab[v].most_common()))
print('tiers', dict(n)); print('label disagrees with sequence', len(wronglab), wronglab[:30])
K = [x for x in o if x['v'] == 'K']
for t in ('A', 'B', 'conflict'): z = [x for x in K if x['tier'] == t]; print(t, len(z), 'proteins', sum(x['wrong'] for x in z), 'residues', sum(x['agg'].get('S', 0) for x in z), [(x['acc'], x['org'], x['lys'], x['ser2']) for x in z] if t != 'A' else '')
z = [x for x in K if x['tier'] != 'conflict']; print('claimed', len(z), 'proteins', sum(x['wrong'] for x in z), 'residues', sum(x['agg'].get('S', 0) for x in z), 'AGG shown as Lys', sum(x['agg'].get('K', 0) for x in z), '| with 2+ AGG at conserved Lys', sum(x['ck'] >= 2 for x in z), 'with 0 or 1', sum(x['ck'] < 2 for x in z), '| sites Lys/Ser', sum(x['ck'] for x in z), sum(x['cs'] for x in z), '| groups', C.Counter(x['grp'] for x in z).most_common(8))
print('Ser genomes with GCT', [(x['acc'], x['org'], x['grp'], x['lys'], round(x['s'], 1)) for x in o if x['v'] == 'S' and x['ser2'] == 'GCT'])
print('CTT+GCT: Lys', tab['K'][('CTT', 'GCT')], 'Ser', tab['S'][('CTT', 'GCT')], 'undecided', tab['?'][('CTT', 'GCT')], 'too few', tab['-'][('CTT', 'GCT')]); u = [x for x in o if x['v'] in '?-' and (x['lys'], x['ser2']) == ('CTT', 'GCT')]; print('of those with no AGG', sum(not x['agg'] for x in u), '| tRNA-Lys CTT in Ser genomes', sum(c for (k, s), c in tab['S'].items() if k == 'CTT'))
fam = C.defaultdict(set); [fam[x['fam']].add(x['v']) for x in o if x['v'] in 'KS' and x.get('tier') != 'conflict' and x['fam']]; print('families', len(fam), 'one meaning', sum(len(v) == 1 for v in fam.values()))
pickle.dump(o, open(D + 'arth/tiers.pkl', 'wb'))
