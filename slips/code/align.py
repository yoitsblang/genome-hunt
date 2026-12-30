import json,re,urllib.request,time,random,collections
random.seed(5); W={}; D={}
for q in ('dna_list.json','dna2_list.json'):
    for w in json.load(open(q)): W[w[5]]=w
for q in ('dna.jsonl','dna2.jsonl'):
    for l in open(q,encoding='utf8'): d=json.loads(l); D[d['run']]=d
A,B,C=[],[],[]
for r,d in D.items():
    if not d['tab'] or not d['total']: continue
    al=d['total']-(d['analysed'] or 0); own=sum(x[3] for x in d['tab'] if x[0]==W[r][3]); 
    if W[r][1]!='row': continue
    (C if al<0.02*d['total'] else A if own>0.9*al else B if own==0 else []).append((r,al,own,d['total']))
pick=[('all',x) for x in random.sample(A,30)]+[('nothing',x) for x in random.sample(B,30)]+[('full',x) for x in random.sample(C,25)]
O=[]
for i in range(0,len(pick),20):
    P=pick[i:i+20]; u='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&retmode=xml&id='+','.join(p[1][0] for p in P)
    x=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script'}),timeout=90).read().decode('utf8','replace'); time.sleep(1.5)
    runs={m[1]:m[0] for m in re.finditer(r'<RUN accession="([A-Z0-9]+)".*?</RUN>',x,re.S)}
    for k,p in P:
        t=runs.get(p[0],''); a=re.search(r'assembly="([^"]+)"',t[:900]); m=re.search(r'<Table name="PRIMARY_ALIGNMENT">.*?<Rows count="(\d+)"',t,re.S); O.append((k,W[p[0]][0],W[p[0]][4][:22],p[0],'not read',p[1],'on label',p[2],'aligned rows',int(m[1]) if m else None,'ref',a[1] if a else None))
json.dump(O,open('align.json','w'))
for k in ('all','nothing','full'):
    L=[o for o in O if o[0]==k]; print(k,len(L),'with reference',sum(o[-1] is not None for o in L),'with aligned rows',sum(bool(o[9]) for o in L))
    for o in L[:7]: print('   ',*o)
