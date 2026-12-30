import json,urllib.request,collections,time,os
from concurrent.futures import ThreadPoolExecutor
F=json.load(open('final2.json',encoding='utf8')); W=collections.Counter()
for f in F: W[f['label']]+=len(f['runs'])
L=[t for t,n in W.items() if n]; O=json.load(open('only.json')) if os.path.exists('only.json') else {}
def c(t):
    if str(t) in O: return t,O[str(t)]
    for k in range(3):
        try:
            x=urllib.request.urlopen(urllib.request.Request(f'https://www.ebi.ac.uk/ena/portal/api/count?result=read_run&query=tax_eq({t})',headers={'User-Agent':'research script'}),timeout=30).read().decode().split()
            return t,int(x[-1])
        except Exception as e: time.sleep(2)
    return t,None
t0=time.time()
with ThreadPoolExecutor(4) as ex:
    for i,(t,n) in enumerate(ex.map(c,L)):
        O[str(t)]=n
        if i%200==0: print(i,round(time.time()-t0),flush=True); json.dump(O,open('only.json','w'))
json.dump(O,open('only.json','w')); N={f['label']:f['label_name'] for f in F}
bad=[t for t in L if O[str(t)] is None]; full=[t for t in L if O[str(t)] is not None and O[str(t)]<=W[t]]; half=[t for t in L if O[str(t)] and W[t]>=O[str(t)]/2]
print('labels',len(L),'no answer',len(bad),'ONLY wrong data',len(full),'at least half wrong',len(half)); print([(N[t],W[t],O[str(t)]) for t in full[:12]])
