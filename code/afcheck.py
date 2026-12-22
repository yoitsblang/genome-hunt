"""Has the wrong protein been copied into the AlphaFold database? Compare the sequence each public model was built from."""
import csv,json,subprocess,time,collections as C
U=list(csv.DictReader(open('release/data/uniprot_entries_to_correct.tsv',encoding='utf8'),delimiter='\t'))
res=C.Counter(); ex=[]; bad=[]
for u in U:
    x=subprocess.run(['curl','-s','--max-time','30','-w','\n%{http_code}','https://alphafold.ebi.ac.uk/api/prediction/'+u['uniprot']],capture_output=True,text=True,encoding='utf8').stdout
    body,_,code=x.rpartition('\n')
    if code=='404': res['no model']+=1; continue
    try: j=json.loads(body)[0]
    except Exception: res['error '+code]+=1; bad.append(u['uniprot']); continue
    s=j.get('uniprotSequence') or j.get('sequence') or ''
    ch=[c for c in u['changes'].split(',') if c]; w=sum(len(s)>=int(c[1:-1]) and s[int(c[1:-1])-1]==c[0] for c in ch)
    k='model built from wrong protein' if w==len(ch) else 'model, some differ' if w else 'model, already right'
    res[k]+=1; ex.append((u['uniprot'],u['reviewed'],u['organism'],len(ch),w,j.get('latestVersion'),j.get('globalMetricValue')))
    time.sleep(.05)
print(res,bad[:10]); print(C.Counter(e[2] for e in ex).most_common(12)); [print(e) for e in ex if e[1]=='reviewed' or 'auris' in e[2]]
json.dump(ex,open('work/data/afcheck.json','w'))
