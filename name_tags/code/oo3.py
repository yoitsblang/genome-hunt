import json,urllib.request,urllib.parse,pickle
par,rank,mer,sci,n2t,com=pickle.load(open('size/tax/names.pkl','rb'))
def lin(t):
    t=int(t); t=mer.get(t,t) if hasattr(mer,'get') else t; L=[]
    for _ in range(60):
        L.append(sci.get(t)); p=par.get(t)
        if p in (None,t,1): break
        t=p
    return L
acc=[f'SAMEA{n}' for n in list(range(123450250,123450650))+list(range(123401000,123401200))]; R=[]
for i in range(0,len(acc),200):
    d=urllib.parse.urlencode(dict(result='sample',includeAccessions=','.join(acc[i:i+200]),fields='sample_accession,scientific_name,tax_id,sample_title,sample_alias,center_name,description',format='json',limit=0)).encode()
    x=urllib.request.urlopen(urllib.request.Request('https://www.ebi.ac.uk/ena/portal/api/search',data=d,headers={'User-Agent':'research script'}),timeout=90).read(); R+=json.loads(x) if x.strip() else []
print(len(R)); import collections; print(collections.Counter(r.get('center_name') for r in R).most_common(6)); O=[r for r in R if 'cean' in (r.get('center_name') or '')]; print(len(O)); print(O[:1])
for r in O:
    L=lin(r['tax_id']) if r['tax_id'] else []
    if not any(x in L for x in ('Actinopteri','Chondrichthyes')): print(r['sample_accession'],r['scientific_name'],r['tax_id'],'|',r['sample_title'],'|',r['sample_alias'],'|',(r.get('description') or '')[:80])
print('=== title against label'); T=[]
for r in O:
    t=' '.join((r['sample_title'] or '').split('(')[0].split()[:2]); ids=n2t.get(t) or n2t.get(t.lower()) or []; ids=ids if isinstance(ids,(list,set,tuple)) else [ids]; ids=[int(i) for i in ids]; cur=int(r['tax_id'])
    if cur in ids or (r['scientific_name'].split()[:2]==t.split()): continue
    lost=[i for i in ids if any(m==cur or mer.get(m)==cur for m in (i//10,))]
    print(r['sample_accession'],r['sample_alias'],'|',r['sample_title'],ids,'| label:',r['scientific_name'],cur,'LOST DIGIT' if lost else '')
