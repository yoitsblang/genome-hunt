"""Fresh look at live records: a few well-known species and 14 random ones from the Lys list, plus the GenBank record each was copied from."""
import re, sys, time, random, pickle, collections as C, urllib.parse
src = open('F:/GenomeHunt/tools/sponge_recount.py', encoding='utf8').read(); a = src.split("if 'fresh' in sys.argv")[0]; exec(a); exec('comp = ' + src.split('\ncomp = ')[1].split("rows = []; none = []")[0])
o = [x for x in pickle.load(open('F:/GenomeHunt/data/arth/tiers.pkl', 'rb')) if x['v'] == 'K' and x['tier'] != 'conflict']; random.seed(11)
want = ['NC_016956', 'NC_050328', 'NC_035547', 'NC_021748', 'NC_003057', 'NC_012835', 'NC_015800', 'NC_009498'] + [x['acc'] for x in random.sample(o, 14)]
def grab(ids): return get(E + 'efetch.fcgi', data=urllib.parse.urlencode(dict(db='nuccore', rettype='gbwithparts', retmode='text', id=','.join(ids))).encode())
def tally(rec):
    seq = re.sub(r'[\s\d]', '', rec.split('\nORIGIN', 1)[1].split('\n', 1)[1]).upper(); c = C.Counter()
    for m in re.finditer(r'\n     CDS\s+(.*?)(?=\n     \S|\nORIGIN)', rec, re.S):
        b = re.sub(r'\n\s+', '\n', m[1])
        if '/translation=' not in b: continue
        loc = b.split('\n/')[0].replace('\n', ''); p = re.sub(r'\s', '', re.search(r'/translation="(.*?)"', b, re.S)[1]); cs = int((re.search(r'/codon_start=(\d)', b) or [0, 1])[1]); s = ''
        for x, y, r in parts(loc): s += seq[x - 1:y].translate(comp)[::-1] if r else seq[x - 1:y]
        s = s[cs - 1:]
        for i, q in enumerate(p):
            if s[3 * i:3 * i + 3] == 'AGG': c[q] += 1
    return dict(c)
t = grab(want); src_ = {}; mine = {x['acc']: x['agg'] for x in o}; bad = 0; L = []
for rec in t.split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if not v: continue
    q = re.search(r'(?:identical to|derived from)\s+([A-Z]{1,2}_?\d+)', re.sub(r'\s+', ' ', rec.split('\nFEATURES')[0])); r = tally(rec); same = r == dict(mine[v[1].split('.')[0]]); bad += not same
    L.append((v[1], re.search(r'ORGANISM\s+(.*)', rec)[1], sorted(set(re.findall(r'/transl_table=(\d+)', rec))), r, 'same as my count' if same else 'DIFFERENT', q and q[1]))
time.sleep(.5); s = {}
for rec in grab([x[5] for x in L if x[5]]).split('\n//'):
    v = re.search(r'^VERSION\s+(\S+)', rec, re.M)
    if v: s[v[1].split('.')[0]] = (sorted(set(re.findall(r'/transl_table=(\d+)', rec))), tally(rec))
for x in L: print(*x[:5], '| copied from', x[5], s.get(x[5]))
print('records', len(L), 'different', bad)
