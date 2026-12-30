import json,urllib.request,time,re
def g(u): return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script'}),timeout=60).read())
tok='';R=[]
while 1:
    j=g('https://api.ncbi.nlm.nih.gov/datasets/v2/genome/bioproject/PRJEB123829/dataset_report?page_size=1000'+('&page_token='+tok if tok else '')); R+=j.get('reports',[]); tok=j.get('next_page_token','')
    if not tok: break
    time.sleep(1)
print('PRJEB123829',len(R)); bad=0
for r in R:
    n=r['assembly_info'].get('assembly_name',''); o=r['organism']['organism_name']; s=re.split(r'_OG',n)[0].replace('_',' ')
    if s.split()[:2]!=o.split()[:2]: bad+=1; print(r['accession'],'|',n,'|',o,r['organism']['tax_id'],'|',r['assembly_info'].get('release_date'))
print('names that differ',bad)
