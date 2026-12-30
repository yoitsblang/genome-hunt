# sort the pairs: neighbours in the lab or not; is A really A?
import json,collections,glob,re
import numpy as np
from numba import njit,prange
from tax import *
from view import labg
W={}; S=collections.defaultdict(set); SI=collections.defaultdict(set)
def norm(s): 
    s=re.sub(r'[^A-Z ]','',s.upper()).strip(); return {'SC':'WELLCOME SANGER INSTITUTE','WELLCOME TRUST SANGER INSTITUTE':'WELLCOME SANGER INSTITUTE','THE WELLCOME TRUST SANGER INSTITUTE':'WELLCOME SANGER INSTITUTE'}.get(s,s)
for f in glob.glob('asm/*.txt'):
    for l in open(f,encoding='utf8'):
        if l[0]=='#': continue
        p=l.rstrip('\n').split('\t')
        if len(p)<20: continue
        w=p[3][:p[3].find('0')] if '0' in p[3] else p[3]; sub=norm(p[16]); r=dict(sub=sub,date=p[14],proj=p[1],name=p[7],acc=p[0],lev=p[11],bs=p[2],tid=int(p[5]),size=p[25],pub=p[37] if len(p)>37 else '')
        if w!='na' and w: W.setdefault(w,r)
        l2=line(int(p[5])); S[sub].add(l2.get('family')); S[sub].add(l2.get('genus')); SI[p[1]].add(l2.get('family'))
print(len(W),'assemblies',len(S),'institutes')
P=[p for p in json.load(open('pairs.json')) if p['K']=='animal']; Y=json.load(open('tiles.json'))
miss=0
for p in P:
    r=W.get(re.sub(r'\d+$','',p['B'])); p['asm']=r
    if not r: miss+=1; p['lab']=None; continue
    p['lab']=(p['al'].get('family') in S[r['sub']]) if p['al'].get('family') else (p['al'].get('genus') in S[r['sub']])
print(len(P),'pairs, no institute found',miss,collections.Counter(p['lab'] for p in P))
# rule 3: nearest other species of the same gene
code=np.full(256,4,np.uint8)
for k,c in enumerate(b'ACGT'): code[c]=k
fam=np.array([ (line(tid(y[0],True)).get('family') or 0) for y in Y]); gen=np.array([(line(tid(y[0],True)).get('genus') or 0) for y in Y]); cl=np.array([(line(tid(y[0],True)).get('class') or 0) for y in Y]); od=np.array([(line(tid(y[0],True)).get('order') or 0) for y in Y])
M={}
for g in 'cb':
    m=np.full((len(Y),400),5,np.uint8)
    for i,y in enumerate(Y):
        if g in y[4]: m[i]=code[np.frombuffer(y[4][g][1].encode(),np.uint8)]
    M[g]=m
@njit(parallel=True,cache=True)
def dist(q,m):
    o=np.empty(len(m),np.int32)
    for i in prange(len(m)):
        if m[i,0]==5: o[i]=999; continue
        d=0
        for j in range(400): d+=q[j]!=m[i,j]
        o[i]=d
    return o
import numba; numba.set_num_threads(3); memo={}
def near(i,g):
    if (i,g) in memo: return memo[(i,g)]
    d=dist(M[g][i],M[g]); d[i]=999; ks=np.argsort(d)[:6]; memo[(i,g)]=[(int(d[k]),int(k)) for k in ks]; return memo[(i,g)]
bad=0
for p in P:
    ok=[]; i=p['i']
    for g in p['g']:
        n=near(i,g); sf=[x for x in n if fam[x[1]]==fam[i] or od[x[1]]==od[i]]; ok.append(bool(sf) and sf[0][0]<=n[0][0]+12)
        p.setdefault('near',{})[g]=[(d,Y[k][0]) for d,k in n[:3]]
    p['real']=any(ok); bad+=not p['real']
print('A not close to its own relatives:',bad)
json.dump(P,open('cls.json','w'))
