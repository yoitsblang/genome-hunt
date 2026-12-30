# whole-genome test: every flagged reference against complete mitochondria of (a) its own name, (b) the other species, from other records
import json,re,time,urllib.request,urllib.parse,collections,numpy as np,os
from idr import kmers,H
from asmid import canon
def ef(u):
    for k in range(6):
        time.sleep(1.05)
        try: return urllib.request.urlopen(urllib.request.Request('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'+u,headers=H),timeout=90).read().decode()
        except Exception as e: err=e; time.sleep(6*(k+1))
    print('ERR',err); return ''
sp2=lambda x:' '.join(x.replace('cf. ','').replace('aff. ','').split()[:2])
K=json.load(open('ref/kr2.json')); sp=sorted({sp2(x['org']) for x in K}|{sp2(x['oth']) for x in K}); ID=json.load(open('ref/w_ids.json')) if os.path.exists('ref/w_ids.json') else {}
for i,s in enumerate(sp):
    if s in ID: continue
    r=ef('esearch.fcgi?db=nuccore&retmode=json&retmax=8&term='+urllib.parse.quote(f'"{s}"[Organism] AND 13000:22000[SLEN] AND (mitochondrion[filter] OR mitochondrion[Title] OR mitochondrial[Title])'))
    try: ID[s]=json.loads(r)['esearchresult'].get('idlist',[])
    except Exception: continue
    if i%60==0: print(i,len(sp),flush=True); json.dump(ID,open('ref/w_ids.json','w'))
json.dump(ID,open('ref/w_ids.json','w')); allid=sorted({i for v in ID.values() for i in v}); print('genomes',len(allid),flush=True)
got=set()
if os.path.exists('ref/w.tsv'): got={l.split('\t')[0] for l in open('ref/w.tsv')}
with open('ref/w.tsv','a') as o:
    todo=[i for i in allid if i not in got]
    for j in range(0,len(todo),25):
        r=ef('efetch.fcgi?db=nuccore&rettype=gb&retmode=xml&id='+','.join(todo[j:j+25])) if 0 else ef('efetch.fcgi?db=nuccore&rettype=fasta&retmode=xml&id='+','.join(todo[j:j+25]))
        for b in re.findall(r'<TSeq>(.*?)</TSeq>',r,re.S):
            f=lambda t:(re.search(f'<{t}>(.*?)</{t}>',b,re.S) or [0,''])[1]
            o.write('\t'.join([f('TSeq_accver'),f('TSeq_orgname'),f('TSeq_defline')[:80],f('TSeq_sequence').upper()])+'\n')
        o.flush()
print('done',flush=True)
