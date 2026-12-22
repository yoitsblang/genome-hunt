"""Write the full record list; find every UniProt entry carrying the wrong translation; list taxonomy entries whose genes disagree."""
import pickle,csv,subprocess,time,collections as C,re,urllib.parse as U
O='release/data/'; R=pickle.load(open('work/data/gb_yeast_res.pkl','rb')); D,M=pickle.load(open('work/data/gb_yeast_t3.pkl','rb')); D={d['acc']:d for d in D}
print('taxonomy says 3 or 1, genes:'); T=C.defaultdict(lambda:[0]*6)
for r in R:
    if r['taxonomy_code']!='4': 
        t=T[(r['taxid'],r['organism'],r['taxonomy_code'],r['family'])]; t[0]+=1
        for i,k in enumerate(('ATA_Met','ATA_Ile','ATA_Leu','CTN_Thr','CTN_Leu')): t[i+1]+=r[k]
for k,v in sorted(T.items(),key=lambda x:x[0][3]): print('  ',k,'records',v[0],'ATA M/I/L',v[1:4],'CTN T/L',v[4:])
def g4(r):  # genes point to table 4
    return r['CTN_Leu']>=2 and r['CTN_Thr']==0 or r['ATA_Ile']>=2 and r['ATA_Met']==0
wrongtax={k[0] for k,v in T.items() if v[4]==0 and v[5]>=1 and v[2]>=1 and v[1]==0}
keep=[r for r in R if r['taxonomy_code']=='4' or r['taxid'] in wrongtax]; seen=C.Counter(r['taxonomy_code'] for r in keep); print('kept',len(keep),seen,'RefSeq',sum(r['accession'].startswith('NC_') for r in keep))
S={}
for r in keep:
    for g,t,a,loc in D[r['accession']]['cds']:
        if t==3 and a: S.setdefault(a,set()).add(r['accession'])
acc=sorted({r['accession'].split('.')[0] for r in keep if not r['accession'].startswith('NC_')}); E={}
for s in range(0,len(acc),25):
    q=' OR '.join('xref:embl-'+a for a in acc[s:s+25]); cur=None
    x=subprocess.run(['curl','-s','--max-time','120','https://rest.uniprot.org/uniprotkb/stream?format=tsv&fields=accession,reviewed,organism_name,sequence&query='+U.quote('('+q+')')],capture_output=True,text=True,encoding='utf8').stdout
    if not x.startswith('Entry'): print('retry needed',s,x[:100]); continue
    for l in x.strip().split('\n')[1:]:
        p=l.split('\t'); E[p[0]]=p[1:]
    time.sleep(.3)
hit={k:v for k,v in E.items() if v[2] in S}; print('UniProt entries linked',len(E),'identical to a table-3 translation',len(hit),'reviewed',sum(v[0]=='reviewed' for v in hit.values()))
pickle.dump((keep,hit,{k:sorted(v) for k,v in S.items()},sorted(wrongtax)),open('work/data/gb_yeast_uni.pkl','wb'))
print(C.Counter(v[1] for v in hit.values()).most_common(15)); print('reviewed:',[(k,v[1]) for k,v in hit.items() if v[0]=='reviewed'][:60])
