"""AGG in arthropod mitochondria: lysine or serine, one genome at a time.
Reference = codons with a settled meaning in OTHER arthropod families (AAA, AAG = Lys; TCN, AGT, AGC = Ser), each family weighted equally, own family left out.
Controls: the same number of codons drawn from the same genome's AAA/AAG (truth Lys) and AGT/AGC/TCN (truth Ser) must come out right."""
import pickle, numpy as np, collections as C, time
t0 = time.time(); D = 'F:/GenomeHunt/data/'
NC = 'TCAG'; COD = [a + b + c for a in NC for b in NC for c in NC]; IX = {c: i for i, c in enumerate(COD)}
info, genes, P = pickle.load(open(D + 'grid_info.pkl', 'rb')); A = np.array([i for i, x in enumerate(info) if 'Arthropoda' in x['tax']]); G = np.load(D + 'grid.npy', mmap_mode='r')[A]
fam = [next((t for t in x['tax'][::-1] if t.endswith('idae')), x['tax'][-2]) for x in (info[i] for i in A)]; F = sorted(set(fam)); fi = np.array([F.index(f) for f in fam]); print('genomes', len(A), 'families', len(F))
K = [IX[c] for c in ('AAA', 'AAG')]; S = [IX[c] for c in ('TCA', 'TCT', 'TCC', 'TCG', 'AGT', 'AGC')]; g_ = IX['AGG']
isK = np.isin(G, K); isS = np.isin(G, S); has = (G >= 0) & (G != g_)
nc = G.shape[1]; kf = np.zeros((len(F), nc), np.float32); sf = kf.copy(); ok = kf.copy()
for f in range(len(F)):
    m = fi == f; h = has[m].sum(0); y = h > 0; ok[f] = y; kf[f, y] = isK[m].sum(0)[y] / h[y]; sf[f, y] = isS[m].sum(0)[y] / h[y]
kt, st, nt = kf.sum(0), sf.sum(0), ok.sum(0)
def llr(f): n = np.maximum(nt - ok[f], 1); a = (kt - kf[f]) / n; b = (st - sf[f]) / n; return np.where(nt - ok[f] >= 20, np.log((a + .01) / (b + .01)), 0.), a, b
rng = np.random.default_rng(5)
def call(L):
    """verdict from per-codon log ratios"""
    n = len(L)
    if n < 3: return '-', 0.
    B = L[rng.integers(0, n, (400, n))].sum(1); s = L.sum(); p = (B > 0).mean()
    return ('K' if p >= .99 and s > 4 else 'S' if p <= .01 and s < -4 else '?'), float(s)
rows = []; ctl = C.Counter()
for r in range(len(A)):
    L, a, b = llr(fi[r]); row = G[r]; j = np.nonzero(row == g_)[0]; n = len(j); v, s = call(L[j]); x = info[A[r]]
    kk = int(((a[j] > .5)).sum()); ss = int((b[j] > .5).sum())
    if n >= 3:
        for nm, m in (('K', np.nonzero(isK[r])[0]), ('S', np.nonzero(isS[r])[0])):
            if len(m) >= n: ctl[nm, call(L[rng.choice(m, n, replace=False)])[0]] += 1
    rows.append(dict(acc=x['acc'], org=x['org'], fam=fam[r], tax=x['tax'], n=n, v=v, s=s, consK=kk, consS=ss))
print('verdicts', C.Counter(z['v'] for z in rows), '(- = fewer than 3 AGG in the scored genes)')
print('controls: truth Lys ->', {k[1]: v for k, v in ctl.items() if k[0] == 'K'}, '| truth Ser ->', {k[1]: v for k, v in ctl.items() if k[0] == 'S'})
print('AGG at positions >50% Lys / >50% Ser in other families, summed: K-genomes', sum(z['consK'] for z in rows if z['v'] == 'K'), sum(z['consS'] for z in rows if z['v'] == 'K'), '| S-genomes', sum(z['consK'] for z in rows if z['v'] == 'S'), sum(z['consS'] for z in rows if z['v'] == 'S'))
grp = C.defaultdict(C.Counter)
for z in rows:
    t = z['tax']; o = next((q for q in t if q in ORD), t[7] if len(t) > 7 else t[-1]) if (ORD := {'Diptera', 'Coleoptera', 'Lepidoptera', 'Hymenoptera', 'Hemiptera', 'Orthoptera', 'Blattodea', 'Mantodea', 'Phasmatodea', 'Odonata', 'Ephemeroptera', 'Plecoptera', 'Trichoptera', 'Neuroptera', 'Psocodea', 'Thysanoptera', 'Collembola', 'Araneae', 'Acari', 'Decapoda', 'Isopoda', 'Amphipoda', 'Cirripedia', 'Copepoda', 'Branchiopoda', 'Scorpiones', 'Pantopoda', 'Myriapoda', 'Siphonaptera', 'Mecoptera', 'Megaloptera', 'Dermaptera', 'Stomatopoda'}) else ''
    grp[o][z['v']] += 1; z['grp'] = o
for o, c in sorted(grp.items(), key=lambda q: -sum(q[1].values()))[:45]: print(f'  {o:22s} {sum(c.values()):5d}  Lys {c["K"]:4d}  Ser {c["S"]:4d}  unsure {c["?"]:4d}  too few {c["-"]:4d}')
pickle.dump(rows, open(D + 'arth/agg.pkl', 'wb')); print('%.0f s' % (time.time() - t0))
