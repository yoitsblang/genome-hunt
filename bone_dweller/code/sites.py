import csv,collections,re,json,statistics as st
from bone3 import H,A
SM={}
for x in('ancientmetagenome-environmental','ancientmetagenome-hostassociated','ancientsinglegenome-hostassociated'):
    for r in csv.DictReader(open(f'amd/{x}_samples.tsv',encoding='utf8'),delimiter='\t'): SM[(r['project_name'],r['sample_name'])]=r
T=collections.Counter()
for i,d in H['PQ723595'].items():
    if 15500<=i<19300:
        for k,c in d.items():
            if c>=20 and k in A: T[(A[k][1],A[k][2],k)]+=1
B=collections.defaultdict(int)
for (p,s,k),n in T.items(): B[(p,s)]=max(B[(p,s)],n)
al={(v[1],v[2]) for v in A.values()}
print('samples on list',len(al),'with >=1 tile',len(B),'>=3',sum(n>=3 for n in B.values()),'>=6',sum(n>=6 for n in B.values()))
O=collections.defaultdict(list)
for (p,s),n in B.items():
    r=SM.get((p,s))
    if n>=3 and r: O[(r['site_name'],r['latitude'],r['longitude'],r['geo_loc_name'])].append((n,r['sample_age'],r.get('sample_host') or r.get('singlegenome_species') or '',r.get('material') or r.get('sample_material') or '',p))
print(len(O),'sites',len({k[3] for k in O}),'countries',collections.Counter(k[3] for k in O).most_common())
for k,v in sorted(O.items(),key=lambda t:-max(x[0] for x in t[1]))[:45]: print(k,len(v),max(v)[:5])
# by material
M=collections.Counter(); MA=collections.Counter()
for x in al:
    r=SM.get(x); 
    if not r: continue
    m=r.get('material') or r.get('sample_material') or '?'; MA[m]+=1; M[m]+=B.get(x,0)>=3
for m,n in MA.most_common(18): print(m,n,M[m],f'{M[m]/n:.2f}')
json.dump([[*k,len(v),max(x[0] for x in v),sorted({x[1] for x in v}),sorted({x[2] for x in v}),sorted({x[3] for x in v})] for k,v in O.items()],open('sites.json','w'),ensure_ascii=False)
