import urllib.request,json,time,random,calendar
import datetime
def nx(y,m,d): return (datetime.date(y,m,d)+datetime.timedelta(1)).isoformat()
from concurrent.futures import ThreadPoolExecutor
random.seed(21)
def get(u,t=60):
    for k in range(2):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script'}),timeout=t).read().decode('utf8','replace')
        except Exception as e: time.sleep(2)
    return ''
def month(ym):
    y,m=ym; S={}; days=list(range(1,calendar.monthrange(y,m)[1]+1)); random.shuffle(days)
    for d in days[:14]:
        x=get(f'https://www.ebi.ac.uk/ena/portal/api/search?result=read_run&query=first_public%3E={y}-{m:02d}-{d:02d}%20AND%20first_public%3C{nx(y,m,d)}%20AND%20(submitted_format=%22*BAM*%22%20OR%20submitted_format=%22*CRAM*%22)&fields=run_accession,study_accession,tax_id,scientific_name,submitted_format,read_count&limit=400&format=tsv')
        for l in x.split('\n')[1:]:
            f=l.split('\t')
            if len(f)>5: S.setdefault(f[1],[]).append(f)
        if len(S)>=14: break
    L=[random.choice(v) for v in S.values()]; random.shuffle(L); return ym,L[:10]
M=[(y,m) for y in (2017,2018,2019,2020,2021,2022) for m in range(1,13)]; R=[]
with ThreadPoolExecutor(4) as ex:
    for ym,L in ex.map(month,M): R+=[['%d-%02d'%ym]+g for g in L]; print(ym,len(L),flush=True); json.dump(R,open('rndm3.json','w'))
open('rndm3_runs.txt','w',newline='\n').write('\n'.join(r[1] for r in R)); print(len(R),'runs')
