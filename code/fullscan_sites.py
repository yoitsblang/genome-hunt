"""Whole-file version of sra2bit_grid.py: reads a downloaded SRA file from start to end and reports the codon seen at chosen genome sites.
Pieces overlap by 6 bytes (24 bases), one base less than the 25-base window, so every window is counted exactly once and none is lost.
usage: fullscan_sites.py file.sra genomeName out.pkl [threads=3]"""
import sys, os, re, pickle, time, collections as C
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from numba import njit
src, org, dst = sys.argv[1:4]; NT = int(sys.argv[4]) if len(sys.argv) > 4 else 3
M = pickle.load(open('F:/GenomeHunt/data/cm1.pkl', 'rb'))[org]; AA = 'ARNDCQEGHILKMFPSTWYV'; res = {}
for x in 'ABC': res.update({f: r['p'] for f, r in pickle.load(open(f'F:/GenomeHunt/data/mito_aln_{x}.pkl', 'rb')).items()})
E = {'A': 0, 'C': 1, 'G': 2, 'T': 3}; tr = str.maketrans('ACGT', 'TGCA'); rc = lambda s: s.translate(tr)[::-1]
def code(s):
    v = 0
    for c in s: v = v * 4 + E[c]
    return v
S = []; L = []; Rr = []; ID = []
def add(c, m, k, f):
    i = len(S); S.append((c, m, k, f)); l, r = f[3:14], f[17:28]
    L.extend([code(l), code(rc(r))]); Rr.extend([code(r), code(rc(l))]); ID.extend([2 * i, 2 * i + 1])
for k, (c, f) in M.items():
    if len(f) != 31 or set(f) - set('ACGT'): continue
    p = res[k[0]][k[1]]; m = AA[p.argmax()] if p.max() > .6 else 'var'
    add(c, m, k, f)                                   # every aligned codon, not only the interesting ones
L = np.array(L); Rr = np.array(Rr); ID = np.array(ID); o = np.argsort(L, kind='stable'); L, Rr, ID = L[o], Rr[o], ID[o]
head = np.full(4**11, -1, np.int32)
for j in range(len(L) - 1, -1, -1): head[L[j]] = j
@njit(nogil=True)
def scan(b, head, L, Rr, ID, cnt):
    w = np.uint64(0); mask = (1 << 22) - 1; n = 0
    for x in b:
        for sh in (6, 4, 2, 0):
            w = ((w << np.uint64(2)) | np.uint64((x >> sh) & 3)); n += 1
            if n < 25: continue
            j = head[int((w >> np.uint64(28)) & np.uint64(mask))]
            if j < 0: continue
            l = L[j]; r = int(w & np.uint64(mask))
            while j < len(L) and L[j] == l:
                if Rr[j] == r: cnt[ID[j], int((w >> np.uint64(22)) & np.uint64(63))] += 1
                j += 1
size = os.path.getsize(src); STEP = 64 << 20; t0 = time.time()
def work(a):
    with open(src, 'rb') as fh: fh.seek(a); d = fh.read(STEP + 6)
    c = np.zeros((2 * len(S), 64), np.int64); scan(np.frombuffer(d, np.uint8), head, L, Rr, ID, c); return a, min(len(d), STEP), c
cnt = np.zeros((2 * len(S), 64), np.int64); tot = 0; per = []
with ThreadPoolExecutor(NT) as ex:
    for a, n, c in ex.map(work, range(0, size, STEP)): cnt += c; tot += n; per.append((a, int(c.sum())))
assert tot == size, (tot, size)
al = 'ACGT'; cod = [x + y + z for x in al for y in al for z in al]; out = [C.Counter() for _ in S]; strand = np.zeros((len(S), 2), np.int64)
for i in range(len(S)):
    for s in (0, 1):
        strand[i, s] = cnt[2 * i + s].sum()
        for q in np.nonzero(cnt[2 * i + s])[0]: out[i][rc(cod[q]) if s else cod[q]] += int(cnt[2 * i + s, q])
pickle.dump(dict(S=S, out=out, bytes=tot, strand=strand, per=per), open(dst, 'wb'))
print(src.split('/')[-1], 'bytes scanned', tot, 'of', size, '| seconds', round(time.time() - t0), '| pieces with hits', sum(h > 0 for _, h in per), 'of', len(per), '| windows', int(cnt.sum()))
def line(lab, f):
    I = [i for i, s in enumerate(S) if f(s)]; t = sum((out[i] for i in I), C.Counter()); cov = [i for i in I if out[i]]
    maj = C.Counter(out[i].most_common(1)[0][0] for i in cov)
    print(f'{lab:<34} sites {len(I)} covered {len(cov)} reads {sum(t.values())}', dict(t.most_common(6)), '| most common codon per site', dict(maj.most_common(5)))
isM = lambda s: s[0] == 'AAG' and s[1] == 'M'
line('AAG at Met sites', isM); line('  same without atp9', lambda s: isM(s) and s[2][0] != 'atp9')
line('AAG at Lys sites', lambda s: s[0] == 'AAG' and s[1] == 'K'); line('AAG at other conserved sites', lambda s: s[0] == 'AAG' and s[1] not in ('M', 'K', 'var')); line('AAG at variable sites', lambda s: s[0] == 'AAG' and s[1] == 'var')
line('ATG at Met sites (control)', lambda s: s[0] == 'ATG' and s[1] == 'M'); line('AAA at Lys sites (control)', lambda s: s[0] == 'AAA' and s[1] == 'K')
print('per AAG site at conserved Met: gene, column, forward/reverse, codons')
for i, s in enumerate(S):
    if isM(s): print('  ', s[2][0], s[2][1], strand[i].tolist(), dict(out[i].most_common(5)))
g = C.defaultdict(lambda: [0, 0, 0])
for i, s in enumerate(S): z = g[s[2][0]]; z[0] += 1; z[1] += bool(out[i]); z[2] += sum(out[i].values())
print('coverage per gene (sites, covered, reads)', {k: tuple(v) for k, v in g.items()})
bad = [(S[i][0], S[i][2], dict(out[i].most_common(3))) for i in range(len(S)) if sum(out[i].values()) >= 20 and out[i][S[i][0]] < .8 * sum(out[i].values())]
print('sites with 20+ reads where RNA disagrees with the genome in over 20% of reads:', len(bad), bad[:15])
