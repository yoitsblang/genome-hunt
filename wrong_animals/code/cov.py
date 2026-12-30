import json,gzip,glob,collections,re
L=json.load(open('wrong2.json')); X=[x for x in L]
need={x['acc'] for x in X}; fs={x['is_'] for x in X}; own={x['sp'].split()[0] for x in X}
S={}; F=collections.defaultdict(list); O=collections.defaultdict(list)
for f in glob.glob('../all/*.fa.gz'):
    t=None
    def fl():
        if not t: return
        a,n=t.split(' ',1); n=re.sub(r'UNVERIFIED\w*: |TPA_asm: ','',n); p=n.split(); sp=' '.join(p[:2]); sp3=' '.join(p[:3]); s=''.join(b)
        if a in need: S[a]=s
        for q in(sp,sp3):
            if q in fs and len(F[q])<40: F[q].append((a,s))
        if p[0] in own and len(O[p[0]])<60: O[p[0]].append((a,sp,s))
    for l in gzip.open(f,'rt'):
        if l[0]=='>': fl(); t=l[1:].strip(); b=[]
        else: b.append(l.strip().upper())
    fl()
RC=str.maketrans('ACGTN','TGCAN'); K=18
def km(s): return {s[i:i+K] for i in range(len(s)-K+1)}
def both(s): return km(s)|km(s.translate(RC)[::-1])
json.dump(S,open('wseq.json','w')); out={}
for x in X:
    s=S[x['acc']]; W=set()
    for a,t in F[x['is_']]:
        if a!=x['acc']: W|=both(t)
    hit=[False]*len(s)
    for i in range(len(s)-K+1):
        if s[i:i+K] in W:
            for j in range(i,i+K): hit[j]=True
    prof=[round(sum(hit[k:k+100])/len(hit[k:k+100]),2) for k in range(0,len(s),100)]
    G=set(); n=0
    for a,sp,t in O[x['sp'].split()[0]]:
        if a!=x['acc'] and a.split('.')[0]!=x['acc'].split('.')[0] and t!=s: G|=both(t); n+=1
    h2=[False]*len(s)
    for i in range(len(s)-K+1):
        if s[i:i+K] in G:
            for j in range(i,i+K): h2[j]=True
    p2=[round(sum(h2[k:k+100])/len(h2[k:k+100]),2) for k in range(0,len(s),100)]
    out[x['acc']]=dict(for_=sum(hit)/len(s),own=sum(h2)/len(s),nown=n,prof=prof,p2=p2); 
json.dump(out,open('cov.json','w'))
seen=set()
for x in sorted(X,key=lambda x:-out[x['acc']]['for_']):
    if x['unv'] or (x['sp'],x['is_']) in seen: continue
    seen.add((x['sp'],x['is_'])); o=out[x['acc']]; print(f"{o['for_']:.0%} other, {o['own']:.0%} own genus ({o['nown']}) | {x['type'][:5]} {x['sp'][:28]} [{x['fam'][:16]}] {x['acc']} = {x['is_'][:26]} [{x['ifam'][:16]}]")
