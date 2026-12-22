"""Tries to break the glass sponge claim. For each target codon: which amino acid family of the same genomes does it behave like,
(a) per order/family of sponge, (b) with resampling, (c) trading places with each candidate. Rival tables: 24 (AGG=Lys), 9 (AAA=Asn), 5 (ATA=Met)."""
import re, sys, pickle, collections as C, numpy as np, itertools
sys.path.insert(0, 'F:/GenomeHunt/tools'); from neighbour import grid, swapmats, IX, COD
AA = 'ARNDCQEGHILKMFPSTWYV'
d = pickle.load(open('F:/GenomeHunt/data/sponge/codonmap.pkl', 'rb'))
tax = {}
for f in ('hexa', 'controls', 'recount', 'all_hexa'):
    for r in open(f'F:/GenomeHunt/data/sponge/{f}.gb', encoding='utf8').read().split('\n//'):
        v = re.search(r'^VERSION\s+(\S+)', r, re.M)
        if v:
            m = re.search(r'ORGANISM.*?\n(.*?)\n(?:REFERENCE|COMMENT|DBLINK)', r, re.S); tax[v[1]] = re.sub(r'\s+', ' ', m[1]).strip('. ').split('; ')
info, genes, P0 = pickle.load(open('F:/GenomeHunt/data/grid_info.pkl', 'rb')); prof = {(g, j): P0[k] for k, (g, j) in enumerate(genes)}
H = {k: v for k, v in d.items() if 'Hexactinellida' in tax.get(k, [])}; print('genomes', len(d), 'glass sponge', len(H))
FAM = {'M': ['ATG'], 'I': ['ATT', 'ATC'], 'L': ['TTA', 'TTG', 'CTA', 'CTT', 'CTC'], 'V': ['GTA', 'GTT', 'GTC', 'GTG'], 'F': ['TTT', 'TTC'], 'T': ['ACA', 'ACT', 'ACC', 'ACG'], 'S': ['TCA', 'TCT', 'TCC', 'TCG', 'AGT', 'AGC'],
       'K': ['AAG'], 'N': ['AAT', 'AAC'], 'R': ['CGA', 'CGT', 'CGC', 'CGG'], 'G': ['GGA', 'GGT', 'GGC', 'GGG'], 'A': ['GCA', 'GCT', 'GCC', 'GCG'], 'Q': ['CAA', 'CAG'], 'W': ['TGG', 'TGA'], 'D': ['GAT', 'GAC'], 'E': ['GAA', 'GAG'], 'H': ['CAT', 'CAC'], 'P': ['CCA', 'CCT', 'CCC', 'CCG'], 'Y': ['TAT', 'TAC'], 'C': ['TGT', 'TGC']}
rng = np.random.default_rng(1)
def verdict(group, target, famK=None):
    """pool the genomes; one vote per distinct (position) so that near copies do not count twice"""
    pos = C.defaultdict(set); T = set()
    for k in group:
        for q, c in H[k][1].items():
            if q in prof: pos[c].add(q)
    T = sorted(pos[target]);
    if len(T) < 5: return None
    F = list(FAM); L = []
    for a in F:
        cs = [c for c in (famK or FAM)[a] if c != target] if a in (famK or FAM) else FAM[a]; k = [q for c in cs for q in pos[c]]
        q = np.mean([prof[x] for x in k], 0) if len(k) >= 5 else np.full(20, .05); q = (q + 2e-3) / (q + 2e-3).sum(); L.append(np.log(q))
    X = np.array([prof[q] for q in T]) @ np.array(L).T; s = X.sum(0); W = C.Counter(F[X[rng.integers(0, len(T), len(T))].sum(0).argmax()] for _ in range(1000)); o = np.argsort(-s)
    return len(T), [(F[i], round(float(s[i] - s[o[0]]), 1)) for i in o[:4]], dict(W.most_common(3))
orders = C.defaultdict(list)
for k in H:
    t = tax[k]; i = t.index('Hexactinellida'); orders[' > '.join(t[i + 1:i + 3])].append(k)
print('\nall glass sponges, distinct positions'); 
for c in ('ATA', 'AGA', 'AGG', 'AAA', 'TGA', 'AAG', 'CGA', 'ATG', 'AGT', 'AAT'): print(' ', c, verdict(list(H), c))
for o, ks in sorted(orders.items()):
    print('\n', o, len(ks), sorted({H[k][0] for k in ks}))
    for c in ('ATA', 'AGA', 'AGG', 'AAA', 'TGA'): print('    ', c, verdict(ks, c))
print('\nATA in each genome'); 
for k in H: print('  ', k, H[k][0][:34], 'positions', len(H[k][1]), 'ATA', verdict([k], 'ATA'))
G, cols = grid([v[1] for v in H.values()]); O, E = swapmats(G)
def sw(w, zs): return '  '.join(f'{z} {O[IX[w], IX[z]] / max(E[IX[w], IX[z]], 1e-9):.1f}x [{O[IX[w], IX[z]]:.0f}/{E[IX[w], IX[z]]:.0f}]' for z in zs)
print('\nswaps between glass sponges (observed over chance)')
print(' AGG:', sw('AGG', ['AGA', 'AGT', 'AGC', 'TCA', 'TCT', 'TCG', 'AAA', 'AAG', 'CGA', 'CGG', 'GGA', 'GGG', 'AAT']))
print(' AGA:', sw('AGA', ['AGG', 'AGT', 'AGC', 'TCA', 'TCT', 'AAA', 'AAG', 'CGA', 'GGA', 'AAT']))
print(' AAA:', sw('AAA', ['AAG', 'AAT', 'AAC', 'CGA', 'GAA', 'CAA']))
print(' ATA:', sw('ATA', ['ATT', 'ATC', 'ATG', 'TTA', 'CTA', 'GTA']))
print(' TGA:', sw('TGA', ['TGG', 'TAA', 'CGA', 'TTA']))
