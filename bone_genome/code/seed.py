import gzip,json,re,sys,collections
from zs import rd
D=json.load(open('../lazarus/cases.json')); duck=D['PQ723595.1'][1][15587:19288]
rc=lambda s:s.translate(str.maketrans('ACGT','TGCA'))[::-1]
K=18; W={}
for s in (duck,rc(duck)):
    for i in range(len(s)-K+1): W.setdefault(s[i:i+K],i if s is duck else -i)
def fa(f):
    if f.endswith('.zst'): yield from rd(f); return
    n=None; s=[]
    op=gzip.open if open(f,'rb').read(2)==b'\x1f\x8b' else open
    for l in op(f,'rt'):
        if l[0]=='>':
            if n: yield n,''.join(s)
            n=l[1:].strip(); s=[]
        else: s.append(l.strip().upper())
    yield n,''.join(s)
if __name__=='__main__':
    for f in sys.argv[1:]:
        R=[]; L=[]
        for n,s in fa(f):
            L.append(len(s)); h=[W[s[i:i+K]] for i in range(len(s)-K+1) if s[i:i+K] in W]
            if len(h)>=20:
                p=[abs(x) for x in h]; R.append((len(h),len(s),n[:46],min(p),max(p),round((s.count('G')+s.count('C'))/len(s),3)))
        z=sorted(L,reverse=True); c=0; t=sum(z)
        for x in z:
            c+=x
            if c>=t/2: break
        print(f,len(L),t,'N50',x,'max',z[0]); 
        for r in sorted(R,reverse=True)[:14]: print('  ',r)
