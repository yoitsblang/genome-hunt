import json,urllib.request,urllib.parse,time,re
R=json.load(open('stitched.json')); rd=lambda a:open(f'gb/{a}.fa').read().split('\n',1)[1].replace('\n','').upper(); q=''
for r in R:
    s=rd(r['refseq']); a,b=r['piece_start']-1,r['piece_end']; L=b-a; m=(a+b)//2; k=min(L,1200)//2; q+=f">{r['refseq']}_{a+1}_{r['piece_matches_common'].split(',')[0].replace(' ','_')}\n{s[m-k:m+k]}\n"
U='https://blast.ncbi.nlm.nih.gov/Blast.cgi'; H={'User-Agent':'research script'}
d=urllib.parse.urlencode(dict(CMD='Put',PROGRAM='blastn',MEGABLAST='on',DATABASE='core_nt',QUERY=q,HITLIST_SIZE=60,EXPECT='1e-20')).encode(); t=urllib.request.urlopen(urllib.request.Request(U,d,H),timeout=120).read().decode(); rid=re.search(r'RID = (\S+)',t).group(1); print(rid,re.search(r'RTOE = (\d+)',t).group(1),flush=True)
for k in range(40):
    time.sleep(62); t=urllib.request.urlopen(urllib.request.Request(U+f'?CMD=Get&FORMAT_OBJECT=SearchInfo&RID={rid}',headers=H),timeout=120).read().decode(); st=re.search(r'Status=(\w+)',t).group(1)
    if st!='WAITING': break
print(st,flush=True); t=urllib.request.urlopen(urllib.request.Request(U+f'?CMD=Get&FORMAT_TYPE=JSON2_S&RID={rid}',headers=H),timeout=300).read().decode(); open('blast.json','w').write(t)
for r in json.loads(t)['BlastOutput2']:
    s=r['report']['results']['search']; print('##',s['query_title'],s['query_len']); seen=[]
    for h in s['hits']:
        x=h['hsps'][0]; n=h['description'][0].get('sciname',''); 
        if n in seen: continue
        seen.append(n); print('   %-34s id %.2f cover %.0f %s'%(n[:34],100*x['identity']/x['align_len'],100*x['align_len']/s['query_len'],h['description'][0]['accession']))
        if len(seen)>=6: break
