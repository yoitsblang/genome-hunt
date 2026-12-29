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
R=json.load(open('micro2.json')); out=[]
for r in R:
    if r['g'] in('NC_072924.1','NC_072923.1','NC_059880.1','NC_058296.1'): continue
    s=G(r['g']); a,b=r['a'],r['b']; D=G(r['don'][0][0]); 
    # walk the edges in 50-letter steps with the donor
    def idd(x,y): return loc(s[max(x,0):y],D)[0]
    A,B=a,b
    while A>100 and idd(A-60,A)>=.95 and b-A<40000: A-=60
    while B<len(s)-100 and idd(B,B+60)>=.95 and B-a<40000: B+=60
    p=s[A:B]; di=[(x[1],x[2],round(np.mean([loc(p[i:i+300],G(x[0]))[0] for i in range(0,max(len(p)-299,1),300)])*100,1)) for x in r['don'][:3]]
    ri=[]
    for x in r['rel'][:3]:
        t=G(x[0]); h=np.mean([loc(p[i:i+300],t)[0] for i in range(0,max(len(p)-299,1),300)])
        L=loc(s[max(A-700,0):max(A-200,1)],t); Q=loc(s[B+200:B+700],t); gap=None
        if L[0]>.8 and Q[0]>.8 and L[2]==Q[2]: gap=(Q[1]-L[1]-500 if L[2]==1 else L[1]-Q[1]-500)-400
        ri.append((x[1],round(h*100,1),round(L[0]*100),round(Q[0]*100),gap))
    out.append(dict(g=r['g'],name=r['name'],fam=r['fam'],A=A,B=B,don=di,rel=ri,nd=r['nd'],lone=r['lone']))
    print(r['g'],r['name'][:30],r['fam'],'| %d-%d = %d letters'%(A,B,B-A),'| donors',di,'| donors by words',r['nd'],'| own (name, identity of piece, flank left, flank right, letters between flanks)',ri,flush=True)
json.dump(out,open('micro3.json','w'))
