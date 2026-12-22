"""Find public mass-spectrometry projects for the species whose records use the wrong code table."""
import subprocess,json,sys,urllib.parse as U,collections as C
Q=sys.argv[1:]; seen={}
for q in Q:
    for pg in range(3):
        u='https://www.ebi.ac.uk/pride/ws/archive/v3/search/projects?keyword='+U.quote(q)+f'&pageSize=100&page={pg}'
        try: d=json.loads(subprocess.run(['curl','-s','--max-time','60',u],capture_output=True,text=True,encoding='utf8').stdout or '[]')
        except Exception as e: print(q,'ERR',e); break
        d=d if isinstance(d,list) else d.get('content') or d.get('_embedded',{}).get('compactprojects',[])
        n=0
        for p in d:
            org=' '.join(map(str,p.get('organisms') or [])); 
            if q.split()[-1].lower() in (org+' '+p.get('title','')).lower() and p['accession'] not in seen: seen[p['accession']]=1; n+=1; print(q,'|',p['accession'],'|',org[:70],'|',(p.get('title') or '')[:110],'|',str(p.get('instruments'))[:50],'|',str(p.get('experimentTypes'))[:40])
        if len(d)<100: break
