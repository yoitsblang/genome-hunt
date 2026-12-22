"""Which amino acid do ATA, AGA, AGG, AAA and TGA stand for in glass sponge mitochondria? Raw DNA only: gene labels in the records are ignored.
Nine variable codons are blanked while aligning, so they cannot influence where they land."""
import re,sys,pickle,collections as C
pre=open('work/tools/relatives.py').read().split("seqs={};")[0].replace("NUMBA_NUM_THREADS']='4'","NUMBA_NUM_THREADS']='1'"); sys.argv=['x']; exec(pre.replace('@njit(cache=True)','@njit'))
Tt=str.maketrans('ACGT','TGCA'); lut={c:i for i,c in enumerate(COD)}; tr=np.array([AA.find(x) if x!='*' else 20 for x in STD]+[20])
for c in('TGA','ATA','AGA','AGG','AAA','AAG','CTG','TAA','TAG'): tr[COD.index(c)]=20
W=('ATA','AGA','AGG','AAA','AAG','TGA','CGA','TCA','ATG','ATT'); out={}
recs=open('data/sponge/controls.gb',encoding='utf8').read().split('\n//\n')+open('data/sponge/hexa.gb',encoding='utf8').read().split('\n//\n'); seen=set()
for r in recs:
    m=re.search(r'VERSION\s+(\S+)',r)
    if not m or '\nORIGIN' not in r: continue
    s=re.sub(r'[^a-z]','',r.split('\nORIGIN',1)[1].split('\n',1)[1]).upper(); org=re.search(r'ORGANISM\s+(.*)',r)[1]
    if s in seen: continue
    seen.add(s); mp={}
    for f in('cox1','cox2','cox3','cob','nad1','nad4','nad5','atp6','atp9','nad3','nad2'):
        p=res[f]['p']; S=np.zeros((len(p),21),np.float32); S[:,:20]=2*np.log2(p/BG); S[:,20]=-1; hits=[]
        for x in(s,s.translate(Tt)[::-1]):
            for fr in range(3):
                cd=np.array([lut.get(x[k:k+3],64) for k in range(fr,len(x)-2,3)]); q=tr[cd]
                for k in range(0,len(q),1100):
                    b,ou=local(S,q[k:k+1500],12.,1.)
                    if b>=70: hits.append((b,cd,k,ou))
        for b,cd,k,ou in sorted(hits,key=lambda h:-h[0]):
            for i in np.nonzero(ou>=0)[0]: 
                if cd[k+i]<64: mp.setdefault((f,int(ou[i])),COD[cd[k+i]])
    out[m[1]]=(org,mp); t={c:C.Counter() for c in W}
    for (f,j),c in mp.items():
        p=res[f]['p'][j]
        if c in t and p.max()>.6: t[c][AA[p.argmax()]]+=1
    print(m[1],'|',org,'| columns',len(mp),'|',' ; '.join(f'{c}: '+' '.join(f'{a}{k}' for a,k in t[c].most_common(4)) for c in W[:7]),flush=True)
pickle.dump(out,open('data/sponge/codonmap.pkl','wb'))
