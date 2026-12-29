import json,re,numpy as np; from fast import num,semi,ident,Genome
rd=lambda a:open(f'gb/{a}.fa').read().split('\n',1)[1].replace('\n','').upper(); C=str.maketrans('ACGTN','TGCAN'); rc=lambda s:s.translate(C)[::-1]; cache={}
def G(a):
    if a not in cache: cache[a]=rd(a)
    return cache[a]
def loc(q,t):  # best place of q in t (both strands): identity, start, strand
    b=(0,-1,0)
    for sd,tt in ((1,t),(-1,rc(t))):
        h={}
        for i in range(0,len(q)-12,3):
            p=tt.find(q[i:i+12]); n=0
            while p>=0 and n<30: h[(p-i)//30]=h.get((p-i)//30,0)+1; p=tt.find(q[i:i+12],p+1); n+=1
        for d,n in sorted(h.items(),key=lambda x:-x[1])[:2]:
            if n<4: continue
            a=max(d*30-40,0); v=1-semi(num(q),num(tt[a:a+len(q)+130]))/len(q)
            if v>b[0]: b=(v,d*30 if sd==1 else len(t)-d*30-len(q),sd)
    return b
