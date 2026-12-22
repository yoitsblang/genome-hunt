"""AGG in arthropods without any protein knowledge: which codon sits opposite AGG at the same position in related genomes, compared with chance?
Done apart for genomes called Lys and genomes called Ser, across families, plus the same for whole orders with one meaning."""
import sys, pickle, numpy as np, collections as C
sys.path.insert(0, 'F:/GenomeHunt/tools'); from neighbour import IX, COD
D = 'F:/GenomeHunt/data/'; o = {x['acc']: x for x in pickle.load(open(D + 'arth/tiers.pkl', 'rb'))}; info = pickle.load(open(D + 'grid_info.pkl', 'rb'))[0]; G = np.load(D + 'grid.npy', mmap_mode='r')
ix = {x['acc']: i for i, x in enumerate(info)}; rng = np.random.default_rng(3); g = IX['AGG']
def pool(acc):   # one genome per family, many draws
    f = C.defaultdict(list); [f[o[a]['fam']].append(a) for a in acc]; return f
def run(name, acc, draws=6, m=40):
    f = pool(acc); O = np.zeros(64); E = np.zeros(64)
    for _ in range(draws):
        fs = rng.permutation(sorted(f))[:m]; A = np.array([G[ix[f[k][rng.integers(len(f[k]))]]] for k in fs])
        for a in range(len(A)):
            for b in range(len(A)):
                if a == b: continue
                ok = (A[a] >= 0) & (A[b] >= 0); n = ok.sum()
                if n < 500: continue
                x, y = A[a][ok], A[b][ok]; O += np.bincount(y[x == g], minlength=64); E += (x == g).sum() * np.bincount(y, minlength=64) / n
    s = lambda z: f"{O[[IX[c] for c in z]].sum() / max(E[[IX[c] for c in z]].sum(), 1e-9):.1f}x"
    print(f"{name:34s} genomes {len(acc):4d} families {len(f):3d} | Lys AAA/AAG {s(['AAA', 'AAG'])} (AAG alone {s(['AAG'])}) | Ser AGT/AGC {s(['AGT', 'AGC'])}, TCN {s(['TCA', 'TCT', 'TCC', 'TCG'])}, AGA {s(['AGA'])} | Arg CGN {s(['CGA', 'CGT', 'CGC', 'CGG'])}", flush=True)
K = [a for a, x in o.items() if x['v'] == 'K' and x['tier'] != 'conflict']; S = [a for a, x in o.items() if x['v'] == 'S']
run('called Lys', K); run('called Ser', S)
for q in ('Blattodea', 'Orthoptera', 'Hymenoptera', 'Decapoda', 'Amphipoda', 'Coleoptera'): run('all ' + q + ' (no call used)', [a for a, x in o.items() if x['grp'] == q])
