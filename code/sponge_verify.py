"""Checks the reviewer's points on the sponge report: taxonomy codes under the class, wrong residues under each existing table, records out of frame."""
import re, sys, time, collections as C, urllib.parse
src = open('F:/GenomeHunt/tools/sponge_recount.py', encoding='utf8').read(); sys.argv = ['x']; exec(src.split("rows = []; none = []")[0])
x = get(E + 'esearch.fcgi?db=taxonomy&retmax=5000&term=' + urllib.parse.quote('txid60882[Subtree]')); ids = re.findall(r'<Id>(\d+)</Id>', x); code = {}
for i in range(0, len(ids), 300):
    y = get(E + 'efetch.fcgi', data=urllib.parse.urlencode(dict(db='taxonomy', retmode='xml', id=','.join(ids[i:i + 300]))).encode()); time.sleep(.4)
    for q in re.split(r'\n<Taxon>\n', y)[1:]:
        a = re.search(r'<TaxId>(\d+)', q); n = re.search(r'<ScientificName>(.*?)<', q); r = re.search(r'<Rank>(.*?)<', q); g = re.search(r'<MGCId>(\d+)', q); code[a[1]] = (n[1], r[1] if r else '', g and int(g[1]))
print('taxa under the class', len(code), C.Counter(v[2] for v in code.values())); five = [v for v in code.values() if v[2] == 5]; print('code 5:', sorted((v[0], v[1]) for v in five)[:40])
gc = open(D + 'gc_live.prt').read(); T = {int(m[1]): dict(zip(COD, m[2])) for m in re.finditer(r'\bid (\d+)\s*,\s*ncbieaa\s+"([^"]+)"', gc)}
wrong = C.Counter(); clean = C.Counter(); nrec = 0; tb_tax = C.Counter(); short = 0
for rec in txt.split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if not v or '/translation=' not in rec: continue
    nrec += 1; seq = re.sub(r'[\s\d]', '', rec.split('\nORIGIN', 1)[1].split('\n', 1)[1]).upper(); short += len(seq) < 2000; w = C.Counter()
    tx = re.search(r'taxon:(\d+)', rec)[1]; tb = re.search(r'/transl_table=(\d+)', rec)[1]; tb_tax[tb, code.get(tx, ('?', '', None))[2]] += 1
    for m in re.finditer(r'\n     CDS\s+(.*?)(?=\n     \S|\nORIGIN)', rec, re.S):
        b = re.sub(r'\n\s+', '\n', m[1])
        if '/translation=' not in b: continue
        loc = b.split('\n/')[0].replace('\n', ''); pr = re.sub(r'\s', '', re.search(r'/translation="(.*?)"', b, re.S)[1]); cs = int((re.search(r'/codon_start=(\d)', b) or [0, 1])[1]); s = ''
        for a, e, r in parts(loc): s += seq[a - 1:e].translate(comp)[::-1] if r else seq[a - 1:e]
        s = s[cs - 1:]
        for i in range(len(pr)):
            c = s[3 * i:3 * i + 3]
            if i == 0 and pr[0] == 'M' or c not in RIGHT: continue
            for t in (4, 5, 9, 24): w[t] += T[t][c] != RIGHT[c]
    wrong += w
    for t in (4, 5, 9, 24): clean[t] += w[t] == 0
print('records', nrec, 'under 2,000 bases', short, '| if all used one table, wrong residues', dict(wrong), 'records with none wrong', dict(clean)); print('record table by taxonomy code', dict(tb_tax))
ref = ''.join
def prots(v):
    rec = next(r for r in txt.split('\n//') if re.search(r'^VERSION\s+' + re.escape(v), r, re.M)); seq = re.sub(r'[\s\d]', '', rec.split('\nORIGIN', 1)[1].split('\n', 1)[1]).upper(); b = next(m[1] for m in re.finditer(r'\n     CDS\s+(.*?)(?=\n     \S|\nORIGIN)', rec, re.S) if re.search(r'cox1|COI|CO1|cox2|oxidase subunit', m[1], re.I)); b = re.sub(r'\n\s+', '\n', b); loc = b.split('\n/')[0].replace('\n', ''); s = ''
    for a, e, r in parts(loc): s += seq[a - 1:e].translate(comp)[::-1] if r else seq[a - 1:e]
    return s, int((re.search(r'/codon_start=(\d)', b) or [0, 1])[1]), re.sub(r'\s', '', re.search(r'/translation="(.*?)"', b, re.S)[1]), re.search(r'ORGANISM\s+(.*)', rec)[1]
K = 5; good = C.Counter()
for rec in txt.split('\n//'):
    if len(rec) > 30000:
        seq = re.sub(r'[\s\d]', '', rec.split('\nORIGIN', 1)[1].split('\n', 1)[1]).upper()
        for m in re.finditer(r'\n     CDS\s+(.*?)(?=\n     \S|\nORIGIN)', rec, re.S):
            b = re.sub(r'\n\s+', '\n', m[1]); loc = b.split('\n/')[0].replace('\n', ''); s = ''
            if '/translation' not in b: continue
            for a, e, r in parts(loc): s += seq[a - 1:e].translate(comp)[::-1] if r else seq[a - 1:e]
            p = ''.join(RIGHT.get(s[i:i + 3], 'X') for i in range(0, len(s) - 2, 3)); good.update({p[i:i + K] for i in range(len(p) - K)})
print('\nframe check: share of 5-letter words also found in whole sponge genomes, in blocks of 40 residues, for frames 0, +1, +2 from the annotated one')
bad = []
for rec in txt.split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if not v or '/translation=' not in rec or len(rec) > 30000: continue
    try: s, cs, p, org = prots(v[1])
    except StopIteration: continue
    fr = []
    for f in range(3):
        q = ''.join(RIGHT.get(s[i:i + 3], 'X') for i in range((cs - 1 + f) , len(s) - 2, 3)); fr.append([sum(q[j:j + K] in good for j in range(i, min(i + 40, len(q) - K))) for i in range(0, len(q) - K, 40)])
    n = min(map(len, fr)); sw = [i for i in range(n) if max(fr[1][i], fr[2][i]) >= fr[0][i] + 8]
    if sw: bad.append(v[1]); print('  ', v[1], org, 'blocks', n, 'better in another frame', len(sw), '| 0:', fr[0], '+1:', fr[1], '+2:', fr[2])
print('records', len(bad))
