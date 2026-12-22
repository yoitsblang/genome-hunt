"""What does TGA mean in each comb jelly family, and what do the deposited proteins show? Each protein is lined up with proteins of OTHER families;
only spots where the other species has TGG (Trp) or a Ser codon (TCN, AGT, AGC) are counted. TGA scores as unknown (X) while aligning."""
import re, sys, collections as C, numpy as np
s = open('F:/GenomeHunt/tools/sponge_perrecord.py', encoding='utf8').read(); a, b = s.split("recs = []\n", 1); a = a.replace("exec(pre)", "exec(pre.replace(\"D + 'recount.gb'\", \"'F:/GenomeHunt/data/cteno/all.gb'\"))"); sys.argv = ['x']; exec(a)
body = b.split("print('records', len(recs))")[0]; recs = []; exec(body)
T4 = dict(TAB[4]); T4['TGA'] = 'X'; code = lambda c: AI.get(T4.get(c, 'X'), 20)
recs = [r for r in recs if 'Insecta' not in r[2]]; fam = lambda l: next((x for x in l[::-1] if x.endswith('idae')), l[-1]); print('comb jelly records with a protein', len(recs), C.Counter(fam(r[2]) for r in recs).most_common(12))
ref = {}
for r in recs:
    if r[3] > 7000 and r[1] not in ref: ref[r[1]] = [(fam(r[2]), r[1], g, cod, np.array([code(c) for c in cod])) for g, tb, cod in r[4]]
print('reference species', [(k, len(v)) for k, v in ref.items()]); SER = {'TCA', 'TCT', 'TCC', 'TCG', 'AGT', 'AGC'}
dep = C.defaultdict(C.Counter); res = C.defaultdict(C.Counter); ctl = C.defaultdict(C.Counter); per = {}
aa = {}
for rec in txt.split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if v: aa[v[1]] = ([re.sub(r'\s', '', x) for x in re.findall(r'/translation="(.*?)"', rec, re.S)], len(re.findall('transl_except', rec)), (re.search(r'^LOCUS.*?(\S+)\s*$', rec, re.M) or [0, ''])[1])
seen = set()
for v, org, lin, L, cds in recs:
    f = fam(lin); t = C.Counter(); w = C.Counter()
    for (g, tb, cod), p in zip(cds, aa[v][0]):
        for c, x in zip(cod, p):
            if c == 'TGA': w[x] += 1
    dep[f].update(w); per[v] = [org, f, L, dict(w), None, aa[v][1:]]
    if L < 7000 and org in seen: continue
    if org in seen and L > 7000 and f != 'Pleurobrachiidae': continue
    seen.add(org)
    for g, tb, cod in cds:
        a_ = np.array([code(c) for c in cod]); al = []
        for ro, z in ref.items():
            for rf, rn, rg, rc, ra in z:
                if rf == f or len(a_) * len(ra) > 6e5: continue
                o, sc = nw(a_, ra, M)
                if sc >= 80: al.append((sc, rc, o))
        al.sort(key=lambda q: -q[0])
        for sc, rc, o in [q for q in al if q[0] > .5 * al[0][0]][:8] if al else []:
            for i, j in enumerate(o):
                if j < 0: continue
                c, d = cod[i], rc[j]; k = 'Trp' if d == 'TGG' else 'Ser' if d in SER else None
                if c == 'TGA': res[f][k or 'other'] += 1; t[k or 'other'] += 1
                elif c in ('TGG', 'TCA', 'AGT'): ctl[c][k or 'other'] += 1
    per[v][4] = dict(t)
print('\nopposite TGA in other families:'); [print('  ', f, dict(c)) for f, c in res.items()]; print('controls', {k: dict(v) for k, v in ctl.items()}); print('deposited TGA residue by family', {k: dict(v) for k, v in dep.items() if v})
print('\nPleurobrachiidae records'); n = C.Counter()
for v, x in per.items():
    if x[1] == 'Pleurobrachiidae': print('  ', v, x[0], x[2], 'TGA shown as', x[3], 'opposite', x[4], 'exceptions', x[5][0], x[5][1]); n['records'] += 1; n['with TGA as W'] += x[3].get('W', 0) > 0; n['W residues'] += x[3].get('W', 0); n['S residues'] += x[3].get('S', 0)
print(dict(n))
