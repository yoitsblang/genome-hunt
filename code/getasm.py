"""Download GenBank assemblies and pull out mitochondrial contigs by conserved protein motifs (motifs contain no Met or Lys)."""
import json,sys,re,gzip,subprocess,os
from concurrent.futures import ThreadPoolExecutor
D='work/data/asm/'; d=json.load(open(D+'a.sum.json',encoding='utf8'))['result']; want=sys.argv[1].split(',')
F="FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"; N='TCAG'; T={a+b+c:F[16*i+4*j+k] for i,a in enumerate(N) for j,b in enumerate(N) for k,c in enumerate(N)}
rc=lambda s:s.translate(str.maketrans('ACGTN','TGCAN'))[::-1]; tr=lambda s:''.join(T.get(s[i:i+3],'X') for i in range(0,len(s)-2,3))
MOT={'cox1':'W[FL]FGHPEV|HH[FMX]FTVG|DTYYVV[AG]HFH','cob':'GATVIT|PEWYFLP|WG[AG]TVI|RAPR','cox3':'HF.FE[AG]|H.LHV','cox2':'GQCSE.CG|CSE[LIV]CG','nad5':'A[AP]TPVS[AS]L[VL]HSST','atp6':'[HQ][AS]Y[VI][FW]'}
CORE={k:re.compile(v) for k,v in MOT.items() if k in('cox1','cob','cox2','nad5')}
def one(a):
    r=[d[u] for u in d['uids'] if d[u]['assemblyaccession']==a][0]; p=r['ftppath_genbank'].replace('ftp://','https://'); b=p.split('/')[-1]; f=D+a+'.fna.gz'
    if not os.path.exists(f): subprocess.run(['curl','-sS','--fail','--max-time','150','-o',f,f'{p}/{b}_genomic.fna.gz'])
    if not os.path.exists(f): return a,r['speciesname'],'download failed'
    S={}; n=None
    for l in gzip.open(f,'rt'):
        if l[0]=='>': n=l[1:].strip(); S[n]=[]
        else: S[n].append(l.strip())
    hits=[]; tot=0; o=open(D+a+'.mt.fa','w')
    for n,s in S.items():
        s=''.join(s).upper(); tot+=len(s)
        if len(s)<1500: pass
        gc=(s.count('G')+s.count('C'))/max(1,len(s)-s.count('N'))
        if gc>.45 and len(s)>400000: continue
        pr=[tr(x[k:]) for x in(s,rc(s)) for k in range(3)]; g={k for k,m in CORE.items() if any(m.search(q) for q in pr)}
        if g and gc<.45 and len(s)<400000: hits.append((n.split()[0],len(s),round(gc,2),sorted(g))); o.write('>%s\n%s\n'%(n,s))
    return a,r['speciesname'],r['biosource']['infraspecieslist'][0]['sub_value'] if r['biosource']['infraspecieslist'] else '',tot,len(S),sorted(hits,key=lambda h:-len(h[3]))[:6]
with ThreadPoolExecutor(2) as ex:
    for x in ex.map(one,want): print(x,flush=True)
