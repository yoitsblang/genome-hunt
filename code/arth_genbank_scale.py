"""How many GenBank arthropod mitogenomes sit in families where every RefSeq genome with a verdict reads AGG as Lys (and the same for Ser, mixed, none)."""
import pickle,urllib.request,urllib.parse,time,re,collections as C,json
o=pickle.load(open('F:/GenomeHunt/data/arth/tiers.pkl','rb')); f=C.defaultdict(C.Counter)
for x in o:
    if x.get('fam') and x['v'] in 'KS' and x.get('tier')!='conflict': f[x['fam']][x['v']]+=1
    elif x.get('fam'): f[x['fam']]['-']+=1
def n(fam):
    q=urllib.parse.urlencode(dict(db='nuccore',retmax=0,term=f'"{fam}"[Organism] AND mitochondrion[filter] AND 12000:30000[SLEN] NOT srcdb_refseq[PROP]'))
    for k in range(4):
        try: return int(re.search(r'<Count>(\d+)',urllib.request.urlopen('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?'+q,timeout=20).read().decode())[1])
        except Exception: time.sleep(1.5)
    return None
K=[a for a,c in f.items() if c['K'] and not c['S']]; M=[a for a,c in f.items() if c['K'] and c['S']]; out={}
for a in K+M: out[a]=n(a); time.sleep(.36)
print('families only Lys',len(K),'GenBank genomes',sum(out[a] or 0 for a in K),'| failed',sum(out[a] is None for a in K+M)); print('families with 3+ judged genomes, only Lys:',len([a for a in K if f[a]['K']>=3]),sum(out[a] or 0 for a in K if f[a]['K']>=3))
print('mixed families',len(M),sum(out[a] or 0 for a in M),M); print('biggest',sorted(((out[a] or 0,a,dict(f[a])) for a in K),reverse=True)[:14]); json.dump(out,open('F:/GenomeHunt/data/arth/genbank_scale.json','w'))
