import json,re,numpy as np,collections,sys
src=open('bc1.py',encoding='utf8').read(); a,b=src.index('import numpy'),src.index('W=[];G=[];M=[]'); exec(src[a:b]); buf=np.zeros(400000,np.uint32)
sp2=lambda x:' '.join(x.replace('cf. ','').replace('aff. ','').split()[:2])
K=json.load(open('ref/k.json')); G=collections.defaultdict(list); base=lambda a:a.split('.')[0]
def wd(s): n=words(T[np.frombuffer(s.encode(),np.uint8)],buf); return np.unique(buf[:n]).copy()
for l in open('ref/w.tsv'):
    p=l.rstrip('\n').split('\t')
    if len(p)==4: G[sp2(p[1])].append((p[0],p[1],p[3]))
Q={}
for e in open('ref/ref.fa').read().split('>')[1:]:
    h,s=e.split('\n',1)
    if any(h==x['acc'] for x in K): Q[h]=s.replace('\n','')
W={}
def ws(ac,s):
    if ac not in W: W[ac]=wd(s)
    return W[ac]
out=[]
for x in K:
    q=Q[x['acc']]; skip={base(x['acc']),x['src']}; win=[wd(q[i:i+1000]) for i in range(0,len(q)-600,1000)]
    def best(sp):
        r=[]
        for ac,org,s in G.get(sp2(sp),[]):
            if base(ac) in skip: continue
            w=ws(ac,s); 
            if len(w)<500: continue
            qq=wd(q); tot=len(np.intersect1d(qq,w,assume_unique=True))/len(qq); 
            if tot>.995 and x['src'] and False: continue
            r.append((round(tot,3),ac,[round(len(np.intersect1d(v,w,assume_unique=True))/max(len(v),1),2) for v in win]))
        return sorted(r,reverse=True)
    A,B=best(x['org']),best(x['oth'])
    x['own_g']=[(t,ac) for t,ac,_ in A][:4]; x['oth_g']=[(t,ac) for t,ac,_ in B][:4]
    if A and B: x['win_oth']=sum(b>a+.1 for a,b in zip(A[0][2],B[0][2])); x['win_own']=sum(a>b+.1 for a,b in zip(A[0][2],B[0][2])); x['nwin']=len(win)
    x['e']=None if not B else bool(B[0][0]>.4 and (not A or B[0][0]>A[0][0]+.1))
json.dump(K,open('ref/k2.json','w'),indent=0)
print(collections.Counter((x['lvl'],x['firm4'],x['e']) for x in K))
for x in K:
    if x['lvl']!='genus same' or 0: print(x['lvl'][0],'F' if x['firm4'] else '-',x['e'],x['acc'],x['org'],'/',x['oth'],'| own',x['own_g'][:3],'| other',x['oth_g'][:2],'win',x.get('win_oth'),x.get('win_own'),x.get('nwin'))
