"""Raw-DNA codon at every profile column for chosen chytrids; saves map with flanking DNA. usage: codonmap.py ACC,ACC out.pkl"""
import re,sys,pickle,collections as C
want=sys.argv[1].split(','); dst=sys.argv[2]; pre=open('work/tools/relatives.py').read().split("seqs={};")[0]; sys.argv=['x']; exec(pre.replace('@njit(cache=True)','@njit'))
t=open('work/data/relatives/chy.gb',encoding='utf8').read().split('\n//\n'); Tt=str.maketrans('ACGT','TGCA'); lut={c:i for i,c in enumerate(COD)}; tr=np.array([AA.find(x) if x!='*' else 20 for x in STD]+[20])
for c in('TGA','ATA','AGA','AGG','AAA','AAG','CTG','TAA','TAG'): tr[COD.index(c)]=20
out={}
for r in t:
    m=re.search(r'VERSION\s+(\S+)',r)
    if not m or m[1] not in want: continue
    o=re.search(r'ORGANISM\s+(.*)',r)[1]; s=re.sub(r'[^a-z]','',r.split('\nORIGIN')[1].split('\n',1)[1]).upper(); mp={}
    for f in('cox1','cox2','cox3','cob','nad1','nad4','nad5','atp6','atp9','nad3','nad2'):
        p=res[f]['p']; S=np.zeros((len(p),21),np.float32); S[:,:20]=2*np.log2(p/BG); S[:,20]=-1; hits=[]
        for x in(s,s.translate(Tt)[::-1]):
            for fr in range(3):
                cd=np.array([lut.get(x[k:k+3],64) for k in range(fr,len(x)-2,3)]); q=tr[cd]
                for k in range(0,len(q),1100):
                    b,ou=local(S,q[k:k+1500],12.,1.)
                    if b>=70: hits.append((b,x,fr,k,ou))
        for b,x,fr,k,ou in sorted(hits,key=lambda h:-h[0]):   # best hit claims the column first
            for i in np.nonzero(ou>=0)[0]:
                a=fr+3*(k+i)
                mp.setdefault((f,int(ou[i])),(x[a:a+3],x[max(0,a-14):a+17]))
    out[o]=mp; print(o,len(mp),flush=True)
pickle.dump(out,open(dst,'wb'))
