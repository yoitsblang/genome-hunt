"""Raw-DNA test on every early-diverging fungal mitogenome. usage: chytrid.py part nparts"""
import re,sys,collections as C
part,nparts=int(sys.argv[1]),int(sys.argv[2]); src=open('work/tools/relatives.py').read()
pre,loop=src.split("seqs={};"); sys.argv=['x']; exec(pre.replace('@njit(cache=True)','@njit'))
t=open('work/data/relatives/chy.gb',encoding='utf8').read().split('\n//\n'); recs=[]
for r in t:
    m=re.search(r'VERSION\s+(\S+)',r)
    if not m or '\nORIGIN' not in r: continue
    o=re.search(r'ORGANISM\s+(.*)',r)[1]; tax=re.sub(r'\s+',' ',re.search(r'ORGANISM.*?\n(.*?)\n(?:REFERENCE|COMMENT|FEATURES)',r,re.S)[1])
    od=re.search(r'\b(\w+ales)\b',tax); recs.append((o,m[1],od[1] if od else tax.split(';')[-2].strip(),re.sub(r'[^a-z]','',r.split('\nORIGIN')[1].split('\n',1)[1]).upper()))
best={}
for o,a,od,s in recs:      # one genome per species, prefer smallest complete one for speed
    if o not in best or len(s)<len(best[o][3]): best[o]=(o,a,od,s)
L=sorted(best.values(),key=lambda x:-len(x[3]))
# balance by length
bins=[[0,[]] for _ in range(nparts)]
for x in L: b=min(bins,key=lambda b:b[0]); b[0]+=len(x[3]); b[1].append(x)
Tt=str.maketrans('ACGT','TGCA'); lut={c:i for i,c in enumerate(COD)}; tr=np.array([AA.find(x) if x!='*' else 20 for x in STD]+[20])
for c in('TGA','ATA','AGA','AGG','AAA','AAG','CTG','TAA','TAG'): tr[COD.index(c)]=20
for o,a,od,s in bins[part][1]:
    cnt={c:C.Counter() for c in('AAG','AAA','ATG')}; ng=0; fr=[]
    for x in(s,s.translate(Tt)[::-1]):
        for f in range(3): fr.append(np.array([lut.get(x[k:k+3],64) for k in range(f,len(x)-2,3)]))
    for f in('cox1','cox2','cox3','cob','nad1','nad4','nad5','atp6','atp9','nad3','nad2'):
        p=res[f]['p']; S=np.zeros((len(p),21),np.float32); S[:,:20]=2*np.log2(p/BG); S[:,20]=-1; done=set()
        for cd in fr:
            q=tr[cd]
            for k in range(0,len(q),1100):
                cc=cd[k:k+1500]; b,out=local(S,q[k:k+1500],12.,1.)
                if b<70: continue
                ng+=1
                for i in np.nonzero(out>=0)[0]:
                    if out[i] in done or cc[i]>63: continue
                    done.add(out[i]); w=COD[cc[i]]
                    if w in cnt and p[out[i]].max()>.6: cnt[w][AA[p[out[i]].argmax()]]+=1
    g=lambda c,x:cnt[c][x]
    print('%-20s %-38s %-12s %7d | AAG M%2d K%2d oth%2d | AAA M%2d K%2d | ATG M%2d K%2d'%(od,o[:38],a,len(s),g('AAG','M'),g('AAG','K'),sum(cnt['AAG'].values())-g('AAG','M')-g('AAG','K'),g('AAA','M'),g('AAA','K'),g('ATG','M'),g('ATG','K')),flush=True)
