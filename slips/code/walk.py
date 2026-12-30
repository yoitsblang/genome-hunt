import json,math,collections,re
import numpy as np
from matplotlib.path import Path
G=json.load(open('geo.json',encoding='utf8')); C={}
for f in json.load(open('map/c_50m.geojson',encoding='utf8'))['features']:
    p=f['properties']; g=f['geometry']; P=g['coordinates'] if g['type']=='MultiPolygon' else [g['coordinates']]
    v=[np.array(q[0]) for q in P]
    for k in('NAME','ADMIN','NAME_LONG','ISO_A3','NAME_EN'): C.setdefault(str(p.get(k)).lower(),v)
AL={'usa':'united states of america','south korea':'south korea','korea':'south korea','viet nam':'vietnam','uk':'united kingdom','russia':'russia','svalbard':'norway'}
def dist(v,lat,lon):  # km to the country, 0 inside
    best=9e9
    for q in v:
        if Path(q).contains_point((lon,lat)): return 0.
        k=math.cos(math.radians(max(-89,min(89,lat)))); a=(q[:-1]-[lon,lat])*[k,1]; b=(q[1:]-[lon,lat])*[k,1]; d=b-a; t=np.clip(-(a*d).sum(1)/np.maximum((d*d).sum(1),1e-12),0,1)
        best=min(best,np.sqrt(((a+d*t[:,None])**2).sum(1)).min()*111.2)
    return best
R=[];un=collections.Counter()
for r in G['rows']:
    if not r['s']: un['same point all along']+=1; continue
    cn=re.split(r'[:,]',r['geo'])[0].strip().lower(); v=C.get(AL.get(cn,cn)); x=r['r']
    if v is None: un['no country: '+cn]+=1; continue
    D=[dist(v,a[1],a[2]) for a in x]; i0=0 if D[0]<=D[-1] else len(x)-1; far=D[-1] if i0==0 else D[0]
    R.append(dict(geo=r['geo'],n=len(x),step=r['s'],home=x[i0],end=x[-1-i0] if i0==0 else x[0],dh=round(D[i0]),de=round(far),out=[a for a,d in zip(x,D) if d>50],dec=('.' in repr(x[i0][1]) and x[i0][1]%1!=0) or x[i0][2]%1!=0,rows=[(a[0],a[1],a[2],round(d)) for a,d in zip(x,D)]))
print(len(G['rows']),un); print('rows with country',len(R),'samples',sum(r['n'] for r in R))
hin=[r for r in R if r['dh']<=50]; o=[r for r in hin if r['de']>50]
print('one end at home',len(hin),'other end outside',len(o),'samples walked out',sum(len(r['out']) for r in o),'arch',collections.Counter(r['home'][0][:4] for r in o))
print('steps',collections.Counter(tuple(r['step']) for r in o)); print('both ends in',[(r['geo'],r['n'],r['home'][1:3],r['end'][1:3]) for r in hin if r['de']<=50][:14]); print('both out',[(r['geo'],r['n'],r['home'][:3],r['end'][1:3],r['dh']) for r in R if r['dh']>50][:14])
print('beyond pole',sum(1 for r in o for a in r['out'] if abs(a[1])>90),'above 66.5',sum(1 for r in o for a in r['out'] if abs(a[1])>66.5))
for r in sorted(o,key=lambda r:-len(r['out']))[:24]: print(r['n'],r['geo'][:34],r['home'][0],r['home'][1:3],'->',r['end'][1:3],r['de'],'km out',len(r['out']),r['home'][6][:30])
json.dump(o,open('walk.json','w',encoding='utf8'),ensure_ascii=False)
F=G['fut']; print('\nyear 2027 or later',sum(2027<=f[1]<9000 for f in F),'9999-type',sum(f[1]>=9000 for f in F),'made later than record by >=2 y',sum(f[1]-int(f[5][:4])>=2 and f[1]<9000 for f in F),collections.Counter(f[0][:4] for f in F if 2027<=f[1]<9000))
