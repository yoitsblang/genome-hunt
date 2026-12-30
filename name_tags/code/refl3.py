# who has already said it? sentences around the accession numbers, three requests at a time, answers kept
import json,re,urllib.request,urllib.parse,time,os,concurrent.futures as cf
H={'User-Agent':'research script'}; os.makedirs('ref/x',exist_ok=True)
C={}
for f in ('ref/k2.json','ref/kr2b.json'):
    for x in json.load(open(f)):
        if x['lvl']!='genus same' or (x['firm4'] and x['e']): C[x['acc']]=x
def get(u):
    for k in range(4):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=45).read().decode()
        except Exception as e: time.sleep(2*(k+1))
    return ''
def search(a):
    x=C[a]; n=[a.split('.')[0]]+([x['src']] if x['src'] else []); q='('+' OR '.join('"%s"'%i for i in n)+')'
    r=get('https://www.ebi.ac.uk/europepmc/webservices/rest/search?query='+urllib.parse.quote(q)+'&format=json&pageSize=60')
    try: return a,[(t.get('pubYear'),t.get('pmcid'),t.get('title','')) for t in json.loads(r)['resultList']['result'] if t.get('pmcid')]
    except Exception: return a,[]
t0=time.time()
with cf.ThreadPoolExecutor(3) as ex: S=dict(ex.map(search,C))
need=sorted({p for v in S.values() for _,p,_ in v}); print(len(C),'cases',sum(map(bool,S.values())),'with papers;',len(need),'papers',round(time.time()-t0),'s',flush=True)
def full(p):
    f=f'ref/x/{p}.txt'
    if not os.path.exists(f):
        x=get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{p}/fullTextXML'); x=re.sub(r'<ref-list.*?</ref-list>','',x,flags=re.S); x=re.sub(r'</(p|td|tr|title|th)>',' . ',x); open(f,'w',encoding='utf8').write(re.sub(r'\s+',' ',re.sub(r'<[^>]+>','',x)))
    return p
with cf.ThreadPoolExecutor(3) as ex:
    for i,_ in enumerate(ex.map(full,need)):
        if i%100==0: print(i,round(time.time()-t0),'s',flush=True)
json.dump(dict(S=S),open('ref/lit3.json','w'),ensure_ascii=False); print('done')
