"""One record at a time: line each deposited glass sponge protein up with the 21 whole genomes and look only at spots where the other sponge
uses an UNAMBIGUOUS codon. AGA/AGG opposite Ser (TCN, AGT, AGC) or Arg (CGN)? ATA opposite Ile (ATT, ATC) or Met (ATG)? AAA opposite AAG or AAT/AAC?
Also flags records that do not look like glass sponge at all, and orders with no whole genome behind them."""
import re, sys, collections as C, numpy as np
src = open('F:/GenomeHunt/tools/sponge_recount.py', encoding='utf8').read(); pre = src.split("rows = []; none = []")[0]; sys.argv = ['x']; exec(pre)
from numba import njit
L_ = [l.split() for l in open('F:/GenomeHunt/data/BLOSUM62') if l[0] != '#']; B = {r[0]: dict(zip(L_[0], map(int, r[1:]))) for r in L_[1:]}; AL = 'ARNDCQEGHILKMFPSTWYVX*'; M = np.array([[B[a][b] for b in AL] for a in AL], np.int32); AI = {a: i for i, a in enumerate(AL)}
@njit(cache=False)
def nw(a, b, M, go=11, ge=1):
    """local alignment, returns index in b for each a (-1 none), score"""
    n, m = len(a), len(b); H = np.zeros((n + 1, m + 1), np.int32); E = np.full((n + 1, m + 1), -9999, np.int32); F = np.full((n + 1, m + 1), -9999, np.int32); best = 0; bi = bj = 0
    for i in range(1, n + 1):
        for j in range(1, m + 1):
            E[i, j] = max(E[i, j - 1] - ge, H[i, j - 1] - go); F[i, j] = max(F[i - 1, j] - ge, H[i - 1, j] - go)
            h = max(0, H[i - 1, j - 1] + M[a[i - 1], b[j - 1]], E[i, j], F[i, j]); H[i, j] = h
            if h > best: best = h; bi = i; bj = j
    o = np.full(n, -1, np.int32); i, j = bi, bj; st = 0
    while i > 0 and j > 0:
        if st == 0:
            if H[i, j] == 0: break
            if H[i, j] == H[i - 1, j - 1] + M[a[i - 1], b[j - 1]]: o[i - 1] = j - 1; i -= 1; j -= 1
            elif H[i, j] == E[i, j]: st = 1
            else: st = 2
        elif st == 1:
            if E[i, j] == H[i, j - 1] - go: st = 0
            j -= 1
        else:
            if F[i, j] == H[i - 1, j] - go: st = 0
            i -= 1
    return o, best
recs = []
for rec in txt.split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if not v or '\nORIGIN' not in rec: continue
    org = re.search(r'^  ORGANISM\s+(.*)', rec, re.M)[1]; lin = re.sub(r'\s+', ' ', re.search(r'ORGANISM.*?\n(.*?)\n(?:REFERENCE|COMMENT|DBLINK)', rec, re.S)[1]).strip('. ').split('; ')
    seq = re.sub(r'[\s\d]', '', rec.split('\nORIGIN', 1)[1].split('\n', 1)[1]).upper(); ft = rec.split('\nFEATURES', 1)[1].split('\nORIGIN', 1)[0]; feats = []
    for line in ft.split('\n')[1:]:
        if re.match(r' {5}\S', line): feats.append([line[5:21].strip(), line[21:].strip(), []])
        elif feats:
            s = line[21:]
            if s.startswith('/'): feats[-1][2].append(s)
            elif feats[-1][2]: feats[-1][2][-1] += s
            else: feats[-1][1] += s.strip()
    cds = []
    for k, loc, q in feats:
        if k != 'CDS' or not any(x.startswith('/translation') for x in q): continue
        cs = next((int(re.search(r'\d+', x)[0]) for x in q if x.startswith('/codon_start')), 1); g = next((x.split('"')[1] for x in q if x.startswith('/gene=')), next((x.split('"')[1] for x in q if x.startswith('/product=')), '?')); tb = next((int(re.search(r'\d+', x)[0]) for x in q if x.startswith('/transl_table')), 1); s = ''
        for a, b, r in parts(loc): s += seq[a - 1:b].translate(comp)[::-1] if r else seq[a - 1:b]
        s = s[cs - 1:]; cod = [s[i:i + 3] for i in range(0, len(s) - 2, 3)]; cds.append((g, tb, cod))
    if cds: recs.append((v[1], org, lin, len(seq), cds))
print('records', len(recs)); code = lambda c: AI.get(RIGHT.get(c, 'X'), 20)
big = [r for r in recs if r[3] > 10000 and not r[0].startswith('NC_')]; ref = [(r[0], r[1], g, cod, np.array([code(c) for c in cod])) for r in big for g, tb, cod in r[4]]; print('reference genomes with proteins', len(big), sorted({r[1] for r in big}), 'proteins', len(ref))
ordof = lambda l: l[l.index('Hexactinellida') + 1:l.index('Hexactinellida') + 3]
print('orders of all records', C.Counter(' > '.join(ordof(r[2])) for r in recs)); print('orders with whole genomes', C.Counter(' > '.join(ordof(r[2])) for r in big))
SER = {'TCA', 'TCT', 'TCC', 'TCG', 'AGT', 'AGC'}; ARG = {'CGA', 'CGC', 'CGG', 'CGT'}; ILE = {'ATT', 'ATC'}; out = []; tot = C.Counter(); posn = C.defaultdict(set)
for v, org, lin, L, cds in recs:
    t = C.Counter(); ids = []
    for g, tb, cod in cds:
        a = np.array([code(c) for c in cod]); al = []
        for rv, ro, rg, rc, ra in ref:
            if ro == org: continue
            if len(a) * len(ra) > 4e6: continue
            o, sc = nw(a, ra, M); al.append((sc, rv, ro, rg, rc, ra, o))
        al.sort(key=lambda z: -z[0]); top = [z for z in al if z[0] >= .5 * al[0][0]][:8]
        z = al[0]; ok = z[6] >= 0; ids.append((round(float((a[ok] == z[5][z[6][ok]]).mean()), 2), int(ok.sum()), len(a), z[2], z[3]))
        for sc, rv, ro, rg, rc, ra, o in top:
            for i, j in enumerate(o):
                if j < 0 or i == 0: continue
                c, d = cod[i], rc[j]
                if c in ('AGA', 'AGG'): k = 'AGR-Ser' if d in SER else 'AGR-Arg' if d in ARG else None
                elif c == 'ATA': k = 'ATA-Ile' if d in ILE else 'ATA-Met' if d == 'ATG' else None
                elif c == 'AAA': k = 'AAA-Lys(AAG)' if d == 'AAG' else 'AAA-Asn' if d in ('AAT', 'AAC') else None
                else: k = None
                if k: t[k] += 1; tot[k] += 1
    out.append((v, org, ' > '.join(ordof(lin)), cds[0][1], t, ids))
print('totals', dict(tot))
print('records with AGR sites that can be judged', sum(x[4]['AGR-Ser'] + x[4]['AGR-Arg'] > 0 for x in out), '| Ser ahead', sum(x[4]['AGR-Ser'] > x[4]['AGR-Arg'] for x in out), '| Arg ahead or tied', [(x[0], x[1], dict(x[4])) for x in out if x[4]['AGR-Arg'] >= max(1, x[4]['AGR-Ser'])])
print('records with ATA sites that can be judged', sum(x[4]['ATA-Ile'] + x[4]['ATA-Met'] > 0 for x in out), '| Ile ahead', sum(x[4]['ATA-Ile'] > x[4]['ATA-Met'] for x in out), '| Met ahead or tied', [(x[0], x[1], dict(x[4])) for x in out if x[4]['ATA-Met'] >= max(1, x[4]['ATA-Ile'])])
low = sorted((i[0], x[0], x[1], i) for x in out for i in x[5]); print('least like any other glass sponge genome:'); [print('  ', z) for z in low[:12]]
t5 = [x for x in out if x[3] == 5]; print('table 5 records'); [print('  ', x[0], x[1], x[2], dict(x[4])) for x in t5]
import pickle; pickle.dump(out, open(D + 'perrecord.pkl', 'wb'))
