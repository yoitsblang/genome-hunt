"""Comb jelly mitochondrial records: which tables they list, what is wrong, and what TGA, ATA, AGA, AGG and AAA stand for."""
import re, sys, time, urllib.request, urllib.parse, collections as C, os
src = open('F:/GenomeHunt/tools/sponge_recount.py', encoding='utf8').read().split("if 'fresh' in sys.argv")[0]; exec(src)
exec('comp = ' + open('F:/GenomeHunt/tools/sponge_recount.py', encoding='utf8').read().split('\ncomp = ')[1].split("rows = []; none = []")[0])
F = 'F:/GenomeHunt/data/cteno/all.gb'
if not os.path.exists(F):
    x = get(E + 'esearch.fcgi?db=nuccore&retmax=9999&term=' + urllib.parse.quote('Ctenophora[organism] AND mitochondrion[filter]')); ids = re.findall(r'<Id>(\d+)</Id>', x); print('records', len(ids)); out = []
    for i in range(0, len(ids), 200): out.append(get(E + 'efetch.fcgi', data=urllib.parse.urlencode(dict(db='nuccore', rettype='gbwithparts', retmode='text', id=','.join(ids[i:i + 200]))).encode())); time.sleep(.5)
    open(F, 'w', encoding='utf8').write(''.join(out))
txt = open(F, encoding='utf8').read(); tab = C.Counter(); big = []; seen = C.Counter(); lens = C.Counter()
for rec in txt.split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if not v or '\nORIGIN' not in rec: continue
    org = re.search(r'^  ORGANISM\s+(.*)', rec, re.M)[1]; L = int(re.search(r'LOCUS\s+\S+\s+(\d+)', rec)[1]); lin = re.sub(r'\s+', ' ', re.search(r'ORGANISM.*?\n(.*?)\n(?:REFERENCE|COMMENT|DBLINK)', rec, re.S)[1])
    n = rec.count('/translation='); ts = re.findall(r'/transl_table=(\d+)', rec); t = '+'.join(sorted(set(ts))) if ts else ('none' if n else '-')
    if n: tab[t] += 1; seen[t, lin.split('; ')[-2] if '; ' in lin else lin] += 1
    if L > 7000: big.append((v[1], org, L, t, n, lin[-60:]))
print('records with protein by table', dict(tab)); print('by family', seen.most_common(20)); print('whole genomes'); [print('  ', b) for b in big]
