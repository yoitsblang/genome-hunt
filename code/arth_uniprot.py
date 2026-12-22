"""How far has it spread? Map the wrong RefSeq proteins of the Lys genomes to UniProt, and check the UniProt sequence itself at each AGG."""
import pickle, re, json, time, sys, urllib.request, urllib.parse, collections as C
from concurrent.futures import ThreadPoolExecutor as T
D = 'F:/GenomeHunt/data/'; o = {x['acc']: x for x in pickle.load(open(D + 'arth/tiers.pkl', 'rb')) if x['v'] == 'K' and x['tier'] != 'conflict'}
R = {r['acc']: r for r in pickle.load(open(D + 'mito.pkl', 'rb')) if r['acc'] in o}; P = {}
for a, r in R.items():
    for c in r['cds']:
        s = (c['seq'] or '')[int(c['cs'] or 1) - 1:].upper(); aa = c['aa'] or ''; p = [i for i in range(len(aa)) if s[3 * i:3 * i + 3] == 'AGG' and aa[i] == 'S']
        if p and c['pid']: P[c['pid']] = (a, c['gene'], p, aa)
print('wrong RefSeq proteins', len(P), 'residues', sum(len(v[2]) for v in P.values()), 'distinct sequences', len({v[3] for v in P.values()}))
def job(ids):
    q = urllib.parse.urlencode({'from': 'RefSeq_Protein', 'to': 'UniProtKB', 'ids': ','.join(ids)}).encode(); j = json.loads(urllib.request.urlopen('https://rest.uniprot.org/idmapping/run', data=q, timeout=40).read())['jobId']
    for _ in range(40):
        s = json.loads(urllib.request.urlopen('https://rest.uniprot.org/idmapping/status/' + j, timeout=40).read())
        if s.get('jobStatus') in (None, 'FINISHED'): break
        time.sleep(2)
    return urllib.request.urlopen(f'https://rest.uniprot.org/idmapping/uniprotkb/results/stream/{j}?format=tsv&fields=accession,reviewed,organism_name,length,sequence,xref_alphafolddb', timeout=90).read().decode()
k = sorted(P); L = [k[i:i + 600] for i in range(0, len(k), 600)]
with T(3) as p: tx = list(p.map(job, L))
U = {}; hit = 0; other = 0
for t in tx:
    for l in t.split('\n')[1:]:
        f = l.split('\t')
        if len(f) < 6: continue
        a, g, pos, aa = P[f[0]]; s = f[5]
        if s == aa: U[f[1]] = (f[0], a, f[2], f[3], len(pos), bool(f[6].strip()) if len(f) > 6 else False)
        else: other += 1
print('UniProt entries with exactly the wrong sequence', len(U), 'residues', sum(v[4] for v in U.values()), 'reviewed', sum(v[2] == 'reviewed' for v in U.values()), 'with an AlphaFold link', sum(v[5] for v in U.values()), 'genomes', len({v[1] for v in U.values()}), '| mapped but different sequence', other)
pickle.dump(U, open(D + 'arth/uniprot.pkl', 'wb')); print(list(U.items())[:4])
