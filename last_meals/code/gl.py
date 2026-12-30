import json,collections,urllib.request,urllib.parse,time,os,sys
from concurrent.futures import ThreadPoolExecutor
from tax import *
P=json.load(open('cls.json')); bad={x['acc'] for x in json.load(open('wrong2.json'))}
Q=[p for p in P if p['real'] and p['Aacc'] not in bad]; F=set()
for p in Q:
    for l in(p['al'],p['bl']):
        if l.get('family'): F.add(nm(l['family']))
F=sorted(F); print(len(Q),'pairs',len(F),'families',flush=True); os.makedirs('globi',exist_ok=True)
def get(f):
    o=f'globi/{f}.csv'
    if os.path.exists(o): return
    u='https://api.globalbioticinteractions.org/interaction?'+urllib.parse.urlencode(dict(sourceTaxon=f,type='csv',limit=100000,fields='interaction_type,target_taxon_path'))
    for k in range(3):
        try:
            b=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script'}),timeout=300).read(); open(o,'wb').write(b); break
        except Exception as e: time.sleep(5+10*k); err=e
    else: print('FAIL',f,err,flush=True)
    time.sleep(.5)
with ThreadPoolExecutor(3) as T: list(T.map(get,F))
print('done',len(os.listdir('globi')))
