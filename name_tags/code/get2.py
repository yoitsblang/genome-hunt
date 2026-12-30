import json,urllib.request,urllib.parse,time,sys,gzip
H={'User-Agent':'research script'}; D='https://api.ncbi.nlm.nih.gov/datasets/v2/genome/taxon/'
def g(u):
    for k in range(8):
        try: return json.loads(urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=240).read())
        except Exception as e: print('wait',e,flush=True); time.sleep(10*(k+1))
tx=sys.argv[1]; tok=''; n=0; o=open(f'full_{tx}.jsonl','w',encoding='utf8')
while True:
    r=g(D+tx+'/dataset_report?page_size=1000&filters.assembly_source=genbank'+('&page_token='+urllib.parse.quote(tok) if tok else ''))
    if n==0: print(tx,'total',r.get('total_count'),flush=True)
    for q in r.get('reports',[]):
        s=q.get('assembly_stats',{}); i=q['assembly_info']; b=i.get('biosample') or {}; de=b.get('description') or {}
        at={x.get('name'):x.get('value') for x in b.get('attributes',[]) if x.get('name') in('scientific_name','organism','sample_name','isolate','strain','isolation_source','host','common name','tolid','specimen_voucher')}
        o.write(json.dumps(dict(a=q['accession'],org=q['organism'].get('organism_name'),tax=q['organism'].get('tax_id'),name=i.get('assembly_name'),date=i.get('release_date'),lev=i.get('assembly_level'),st=i.get('assembly_status'),chr=s.get('total_number_of_chromosomes'),len=int(s.get('total_sequence_length') or 0),gc=s.get('gc_percent'),sub=i.get('submitter'),bp=[(p['accession'],p.get('title')) for L in i.get('bioproject_lineage',[]) for p in L['bioprojects']][:3],bs=b.get('accession'),bt=de.get('title'),bc=(de.get('comment') or '')[:200],bo=(de.get('organism') or {}).get('organism_name'),at=at,com=(i.get('comments') or '')[:300]),ensure_ascii=False)+'\n'); n+=1
    tok=r.get('next_page_token','')
    if n%5000<1000: print(tx,n,flush=True)
    if not tok: break
    time.sleep(.4)
print(tx,'done',n,flush=True)
