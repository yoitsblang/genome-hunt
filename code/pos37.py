"""Base 37 (right after the CAU anticodon) of mitochondrial tRNA-Met(CAU) genes across all RefSeq fungi, from ARAGORN calls."""
import pickle,subprocess,re,collections as C
R=pickle.load(open('work/data/mito.pkl','rb')); A='work/bin/aragorn.exe'; tmp='work/data/fungi_mt.fa'; info={}
with open(tmp,'w') as o:
    for r in R:
        if 'Fungi' in r['tax']: info[r['acc']]=(r['org'],[x.strip(' .') for x in r['tax'].split(';')],r['seq']); o.write('>%s\n%s\n'%(r['acc'],r['seq']))
out=subprocess.run([A,'-t','-gc4','-l','-w',tmp],capture_output=True,text=True,timeout=500).stdout
tr=str.maketrans('ACGT','TGCA'); cnt=C.defaultdict(C.Counter); sp=C.defaultdict(dict); cur=None; n=0
for l in out.split('\n'):
    if l[:1]=='>': cur=l[1:].split()[0]; continue
    m=re.match(r'\d+\s+tRNA-(\S+)\s+(c?)\[(-?\d+),(\d+)\]\s+(\d+)\s+\((\w+)\)',l.strip())
    if not m or cur not in info or m[6]!='cat': continue
    a,b=int(m[3]),int(m[4]); s=info[cur][2][max(a-1,0):b]; s=s.translate(tr)[::-1] if m[2] else s; p=int(m[5])-1
    if s[p:p+3]!='CAT': p=next((q for q in(p-1,p+1,p-2,p+2) if s[q:q+3]=='CAT'),-1)
    if p<0: continue
    n+=1; loop=s[p-2:p+5]; ph=next((t for t in info[cur][1] if t.endswith('mycota')),'?'); sp[cur].setdefault(s[p+3],[]).append((loop,s)); cnt[ph][s[p+3]]+=1
print('fungal genomes',len(info),'tRNA(CAU) genes',n,'in',len(sp),'genomes'); 
for k,v in cnt.items(): print('  ',k,dict(v))
print('genomes with at least one G37 tRNA(CAU):')
for a,d in sp.items():
    if 'G' in d: print('   ',a,info[a][0],' > '.join(info[a][1][2:6]),{b:len(x) for b,x in d.items()},[x[0] for x in d['G']][:3])
