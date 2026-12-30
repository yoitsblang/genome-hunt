import json,urllib.request,time
H={'User-Agent':'research script'}
def g(u):
    for k in range(5):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers=H),timeout=90).read().decode()
        except Exception as e: err=e; time.sleep(4*(k+1))
    return 'ERR '+str(err)
acc='''GCA_902459835.1 GCA_990208332.1 GCA_990208390.1 GCA_977968035.1 GCA_977968465.1 GCA_977968725.1 GCA_977966535.1 GCA_977966525.1 GCA_977968625.1 GCA_977969515.1 GCA_977968595.1'''.split()
out={}
for a in acc:
    r=g('https://www.ebi.ac.uk/ena/portal/api/search?result=assembly&query=assembly_accession=%22'+a[:-2]+'%22&fields=accession,scientific_name,sample_accession,study_accession,assembly_name&format=json')
    try: j=json.loads(r)[0]
    except Exception: j={}; print(a,r[:150])
    s=j.get('sample_accession','')
    runs=[]
    if s:
        r=g(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={s}&result=read_run&fields=run_accession,scientific_name,instrument_model,library_strategy,base_count,fastq_bytes,sample_title&format=json')
        try: runs=json.loads(r)
        except Exception: print(a,s,r[:120])
    out[a]=dict(asm=j,runs=runs)
    print(a,j.get('scientific_name'),s,j.get('study_accession'),[(x['run_accession'],x['scientific_name'],x['instrument_model'],x['library_strategy'],x['base_count']) for x in runs][:3],flush=True)
    time.sleep(.5)
json.dump(out,open('runs_g.json','w'),indent=1)
