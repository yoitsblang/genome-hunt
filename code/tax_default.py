"""Record table, taxonomy default and genes: where do they disagree, outside the groups already reported (yeasts, arthropod AGG, sponges, comb jellies)?
Per codon, one genome at a time: only codons where the tables in question differ, judged at conserved positions, AAA/AAG and so on."""
import pickle, re, collections as C, numpy as np
D = 'F:/GenomeHunt/data/'; info, genes, P = pickle.load(open(D + 'grid_info.pkl', 'rb')); G = np.load(D + 'grid.npy', mmap_mode='r'); AA = 'ARNDCQEGHILKMFPSTWYV'
NC = 'TCAG'; COD = [a + b + c for a in NC for b in NC for c in NC]; IX = {c: i for i, c in enumerate(COD)}
T = {int(m[1]): m[2] for m in re.finditer(r'\bid (\d+)\s*,\s*ncbieaa\s+"([^"]+)"', open(D + 'sponge/gc_live.prt').read())}
mis, tid = pickle.load(open(D + 'tax_mismatch.pkl', 'rb')); code = pickle.load(open(D + 'taxcodes.pkl', 'rb')); top = P.argmax(1); st = P.max(1) > .6
print('record table differs from taxonomy:', {k: len(v) for k, v in sorted(mis.items(), key=lambda q: -len(q[1]))})
seen = C.defaultdict(list)
for i, x in enumerate(info):
    if 'Embryophyta' in x['tax'] or x['tt'] not in T: continue
    t = code.get(tid.get(x['acc'])); r = np.asarray(G[i]); ok = (r >= 0) & st
    if ok.sum() < 300: continue
    n = np.zeros((64, 20), int); np.add.at(n, (r[ok], top[ok]), 1)
    fit = {}
    for k, a in T.items():       # conserved sites that contradict / support a table, for the nine codons that vary, needing a clear majority
        good = bad = 0
        for c in ('AAA', 'ATA', 'AGA', 'AGG', 'TGA', 'CTG', 'CTA', 'CTT', 'CTC', 'TAA', 'TAG', 'AAG'):
            z = n[IX[c]]; m = z.sum()
            if m < 4: continue
            w = a[IX[c]]; h = z[AA.index(w)] if w != '*' else 0
            if h >= .4 * m: good += m
            elif z.max() >= .5 * m and AA[z.argmax()] != w and not (c in ('ATA', 'CTG', 'CTA', 'CTT', 'CTC') and {w, AA[z.argmax()]} <= set('ILMV')): bad += m
        fit[k] = bad
    b = min(fit.values())
    if fit[x['tt']] > b + 3 or (t in fit and fit[t] > b + 3):
        best = [k for k, v in fit.items() if v == b]
        show = {c: dict(C.Counter({AA[j]: int(v) for j, v in enumerate(n[IX[c]]) if v}).most_common(3)) for c in ('AAA', 'AGA', 'AGG', 'TGA', 'TAA', 'TAG', 'AAG') if n[IX[c]].sum() >= 4 and any(T[x['tt']][IX[c]] != T[k][IX[c]] for k in best[:1])}
        grp = next((q for q in ('Arthropoda', 'Hexactinellida', 'Fungi', 'Platyhelminthes', 'Hemichordata', 'Echinodermata', 'Nematoda', 'Mollusca', 'Annelida', 'Chordata', 'Cnidaria', 'Porifera', 'Ctenophora', 'Chlorophyta', 'Rhodophyta') if q in x['tax']), x['tax'][1])
        seen[grp].append((x['acc'], x['org'], 'record', x['tt'], 'taxonomy', t, 'better', best[:4], show))
for g, v in sorted(seen.items(), key=lambda q: -len(q[1])):
    print('\n', g, len(v)); [print('   ', *z) for z in v[:14 if g != 'Arthropoda' else 3]]
