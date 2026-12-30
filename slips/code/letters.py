# read the DNA letters themselves: which reference genome do the reads of a run match, the label's or the other one's
import urllib.request,zlib,json,time,sys,os
UA={'User-Agent':'research script'}
REF={'pneumonia germ':'NC_003028.3','anthrax':'NC_003997.3','tuberculosis':'NC_000962.3','botulism':'NC_009495.1','tetanus':'NC_004557.1','leprosy':'NC_002677.1','diphtheria':'NC_002935.2','Salmonella Typhi':'NC_003198.1','Salmonella Typhimurium':'NC_003197.2','listeria':'NC_003210.1'}
def get(u,n=None,t=90):
    h=dict(UA); 
    if n: h['Range']=f'bytes=0-{n}'
    for k in range(3):
        try: return urllib.request.urlopen(urllib.request.Request(u,headers=h),timeout=t).read()
        except Exception as e: err=e; time.sleep(3)
    raise err
C=str.maketrans('ACGT','TGCA'); K=31; S={}
for n,a in REF.items():
    fn=f'rd/{a}.fa'
    if not os.path.exists(fn): open(fn,'wb').write(get(f'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=fasta&id={a}')); time.sleep(1.5)
    s=''.join(open(fn).read().split('\n')[1:]).upper(); S[n]={s[i:i+K] for i in range(len(s)-K+1)}; print(n,a,len(s),flush=True)
R={'ERR3261294':'anthrax','ERR3283726':'botulism','ERR3261359':'tuberculosis','ERR3261355':'leprosy','ERR3283932':'tetanus','ERR3283893':'diphtheria','ERR3283870':'listeria','ERR2799511':'(southern beech)','ERR2799513':'(Antarctic beech)','ERR3332646':'(macaque)','ERR3332600':'(macaque leonina)'}
out={}
for r,lab in R.items():
    try:
        j=json.loads(get(f'https://www.ebi.ac.uk/ena/portal/api/filereport?accession={r}&result=read_run&fields=run_accession,scientific_name,sample_accession,fastq_ftp&format=json'))[0]; u='https://'+j['fastq_ftp'].split(';')[-1]
        d=zlib.decompressobj(31); x=d.decompress(get(u,2500000)).decode('ascii','replace').split('\n'); L=[q for q in x[1::4] if len(q)>=60][:20000]
    except Exception as e: print(r,lab,repr(e)[:90]); continue
    c={n:0 for n in S}; none=0
    for q in L:
        rc=q.translate(C)[::-1]; ks=[q[i:i+K] for i in range(0,len(q)-K+1,7)]+[rc[i:i+K] for i in range(0,len(q)-K+1,7)]; h=0
        for n,s in S.items():
            if any(k in s for k in ks): c[n]+=1; h=1
        none+=not h
    out[r]=dict(label=j['scientific_name'],sample=j['sample_accession'],reads=len(L),match={n:v for n,v in c.items()},none=none)
    print(r,j['scientific_name'],len(L),'reads |',', '.join(f'{n} {100*v/len(L):.1f}%' for n,v in sorted(c.items(),key=lambda x:-x[1])[:4]),'| label:',f"{100*c.get(lab,0)/len(L):.2f}%" if lab in c else '-','| none',f'{100*none/len(L):.0f}%',flush=True)
json.dump(out,open('letters.json','w'),indent=1)
