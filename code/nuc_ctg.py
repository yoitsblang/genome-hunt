"""Is CTG methionine in Nuclearia simplex? One-genome profile test (as ata_profile.py) for CTG, with the false-alarm rate measured on every other genome,
gene-by-gene leave-one-out, and the site list."""
import sys, pickle, numpy as np, collections as C
sys.path.insert(0, 'F:/GenomeHunt/tools')
AA = 'ARNDCQEGHILKMFPSTWYV'; NC = 'TCAG'; COD = [a + b + c for a in NC for b in NC for c in NC]; IX = {c: i for i, c in enumerate(COD)}
FAM = {'M': ['ATG'], 'L': ['TTA', 'TTG', 'CTA', 'CTT', 'CTC'], 'I': ['ATT', 'ATC', 'ATA'], 'V': ['GTA', 'GTT', 'GTC', 'GTG'], 'F': ['TTT', 'TTC'], 'T': ['ACA', 'ACT', 'ACC', 'ACG'], 'S': ['TCA', 'TCT', 'TCC', 'TCG', 'AGT', 'AGC'], 'K': ['AAA', 'AAG'], 'A': ['GCA', 'GCT', 'GCC', 'GCG'], 'Q': ['CAA', 'CAG']}
info, genes, P = pickle.load(open('F:/GenomeHunt/data/grid_info.pkl', 'rb')); G = np.load('F:/GenomeHunt/data/grid.npy', mmap_mode='r')
def table(row, target, skip=None):
    c = np.nonzero(row == IX[target])[0]
    if skip is not None: c = c[~skip[c]]
    L = []
    for a in FAM:
        k = np.isin(row, [IX[x] for x in FAM[a] if x != target]); q = P[k].mean(0) if k.sum() >= 5 else np.full(20, .05); q = (q + 2e-3) / (q + 2e-3).sum(); L.append(np.log(q))
    return c, P[c] @ np.array(L).T
F = list(FAM); n = [i for i, x in enumerate(info) if x['acc'].startswith('NC_020369')][0]; row = np.asarray(G[n]); print(info[n]['org'], info[n]['acc'], 'positions filled', int((row >= 0).sum()), 'of', len(row))
c, X = table(row, 'CTG'); s = X.sum(0); o = np.argsort(-s); print('CTG uses', len(c), '| score of each meaning, best first (natural log, higher is better):', [(F[k], round(float(s[k]), 1)) for k in o])
rng = np.random.default_rng(1); W = C.Counter(F[X[rng.integers(0, len(c), len(c))].sum(0).argmax()] for _ in range(2000)); print('resampling winners', dict(W)); mi, li = F.index('M'), F.index('L')
gn = np.array([genes[j][0] if isinstance(genes[j], (tuple, list)) else genes[j] for j in range(len(row))]) if len(genes) == len(row) else None
if gn is None: print('genes object', type(genes), len(genes), str(genes)[:300])
else:
    for g in sorted(set(gn[c])):
        k = gn[c] != g; print('  without', g, 'uses', int(k.sum()), 'Met minus Leu %.1f' % (X[k, mi] - X[k, li]).sum(), 'best', F[X[k].sum(0).argmax()])
    for j, x in zip(c, X): p = P[j]; q = np.argsort(-p)[:4]; print('  ', genes[j], ' '.join(f'{AA[a]}{p[a]:.2f}' for a in q), '| Met-Leu %.1f' % (x[mi] - x[li]))
hits = []; tested = 0; diff = []
for i, x in enumerate(info):
    r = np.asarray(G[i]); k = int((r == IX['CTG']).sum())
    if k < 8: continue
    c2, X2 = table(r, 'CTG'); s2 = X2.sum(0); tested += 1; d = float(s2[mi] - s2[li]) / k; diff.append((d, x['org'], x['acc'], k, F[s2.argmax()], x.get('tt')))
diff.sort(reverse=True); print('genomes with 8 or more CTG tested', tested); print('verdicts', C.Counter(z[4] for z in diff)); print('Met beats Leu in', sum(z[0] > 0 for z in diff)); [print('  ', round(z[0], 3), *z[1:]) for z in diff[:12]]
