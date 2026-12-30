import json,re,sys,collections,pickle,glob
par,rank,mer,sci,nm,com=pickle.load(open('tax/names.pkl','rb')); N={}
def lin(t):
    if t in N: return N[t]
    o=[]; u=t
    while u and u!=1: o.append(u); u=par.get(u,0)
    N[t]=o; return o
def at(t,r): return next((x for x in lin(t) if rank.get(x)==r),None)
R=[json.loads(l) for f in glob.glob('full_*.jsonl') for l in open(f,encoding='utf8')]; pat=re.compile(r'\b([A-Z][a-z]{2,})\s+(?:x\s+|×\s+)?([a-z]{3,}(?:-[a-z]+)?)\b')
bad=re.compile(r'isolat|host|gall |endophyt|collect|parasit|biome|infect|associat|from |symbio|pathogen|on |in |of |with |and |vs',re.I); out=[]
for r in R:
    t=mer.get(r['tax'],r['tax']); L=set(lin(t)); g=at(t,'genus'); fa=at(t,'family'); H=[]
    T=[('project',x) for a,x in r['bp'][:2] if x]+[('sample title',r['bt'] or ''),('sample note',r['bc'] or ''),('sample name',str(r['at'].get('sample_name') or '')),('sample label',r['bo'] or ''),('sample scientific_name',str(r['at'].get('scientific_name') or '')),('sample organism',str(r['at'].get('organism') or ''))]
    for k,x in T:
        m=re.match(r'\W*([A-Z][a-z]{2,})\s+(?:x\s+|×\s+)?([a-z]{3,}(?:-[a-z]+)?)\b',x)
        if not m: continue
        U={mer.get(u,u) for u in nm.get(' '.join(m.groups()),())}; U={u for u in U if 10239 not in lin(u) and rank.get(u) in('species','subspecies','varietas','strain','forma','no rank','isolate')}
        if not U or any(u in L or t in lin(u) or (g and at(u,'genus')==g) for u in U): continue
        if k in('project','sample title','sample note') and bad.search(x[m.end():m.end()+60]) : weak=1
        else: weak=0
        H.append((weak,k,' '.join(m.groups()),sorted(U)[0],x[:120]))
    if H:
        h=min(H); f2=at(h[3],'family'); out.append(dict(weak=h[0],fam=f2!=fa,a=r['a'],org=r['org'],f1=sci.get(fa),name=r['name'],chr=r['chr'],mb=round(r['len']/1e6,1),gc=r['gc'],where=h[1],other=h[2],f2=sci.get(f2),text=h[4],sub=r['sub'],date=r['date'],bs=r['bs'],tax=t,tax2=h[3],T=[x[:80] for _,x in T if x]))
json.dump(out,open('paper3.json','w'),ensure_ascii=False,indent=0); print(len(R),'genomes; hits',len(out),'strong',sum(not o['weak'] for o in out),'other family strong',sum(not o['weak'] and o['fam'] for o in out))
for fam in (True,False):
    print('=====','other family' if fam else 'other genus, same family'); seen=set()
    for o in sorted(out,key=lambda o:(o['sub'] or '',o['org'])):
        if o['weak'] or o['fam']!=fam: continue
        k=(o['org'],o['other'])
        if k in seen: continue
        seen.add(k); print(o['a'],o['org'][:34],f"[{o['f1']}]",o['name'][:22],o['chr'],o['mb'],o['gc'],'|',o['where'],':',o['other'],f"[{o['f2']}]",'|',o['text'][:60],'|',(o['sub'] or '')[:22],o['date'][:7],o['tax'],o['tax2'])
