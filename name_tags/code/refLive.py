import json,re,time,urllib.request
rows=json.load(open('ref/table.json')); ids=[r['reference'] for r in rows]; H={'User-Agent':'research script'}; L={}
for j in range(0,len(ids),40):
    for k in range(5):
        try: t=urllib.request.urlopen(urllib.request.Request('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gb&retmode=text&seq_stop=1&id='+','.join(ids[j:j+40]),headers=H),timeout=120).read().decode(); break
        except Exception as e: time.sleep(8)
    for r in t.split('\n//')[:-1]:
        v=re.search(r'VERSION\s+(\S+)',r).group(1); L[v]=dict(org=re.search(r'ORGANISM\s+(.*)',r).group(1),date=re.search(r'LOCUS.*?(\d\d-\w{3}-\d{4})',r).group(1),rev='REVIEWED' if 'REVIEWED REFSEQ' in r else ('VALIDATED' if 'VALIDATED REFSEQ' in r else ('PROVISIONAL' if 'PROVISIONAL' in r else '')),unver='UNVERIFIED' in r,sub=re.findall(r'Submitted \((\d\d-\w{3}-\d{4})\)',r))
    time.sleep(1.2)
json.dump(L,open('ref/live.json','w')); import collections
print(len(ids),'asked',len(L),'live; name changed:',[(r['reference'],r['label'],L[r['reference']]['org']) for r in rows if r['reference'] in L and L[r['reference']]['org']!=r['label']],'missing',[r['reference'] for r in rows if r['reference'] not in L],collections.Counter(v['rev'] for v in L.values()),sum(v['unver'] for v in L.values()))
y=sorted(int(v['sub'][-1][-4:]) for v in L.values() if v['sub']); print('submitted',y[0],y[len(y)//2],y[-1])
S=json.load(open('ref/lit3.json')); print('open papers that name these records:',len({p for r in rows for _,p,_ in S.get(r['reference'],[])}))
