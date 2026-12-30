# NCBI's own species reading (STAT) of public runs. In: file with run numbers. Out: jsonl run -> totals and the lines above 0.3 percent
import sys,json,time,urllib.request,threading,queue,os
src,out=sys.argv[1:3]; N=int(sys.argv[3]) if len(sys.argv)>3 else 3
have=set()
if os.path.exists(out): have={json.loads(l)['run'] for l in open(out,encoding='utf8') if l.strip()}
Q=queue.Queue(); [Q.put(r) for r in dict.fromkeys(open(src).read().split()) if r not in have]; print(Q.qsize(),'to fetch',flush=True)
O=open(out,'a',encoding='utf8'); L=threading.Lock(); C={'ok':0,'none':0,'err':0}
def one():
    while True:
        try: r=Q.get_nowait()
        except queue.Empty: return
        d=None
        for k in range(2):
            try: d=json.loads(urllib.request.urlopen(urllib.request.Request('https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_taxonomy?cluster_name=public&acc='+r,headers={'User-Agent':'research script'}),timeout=20).read()); break
            except Exception as e: d=None; time.sleep(2)
        with L:
            if d is None: C['err']+=1
            else:
                d=d[0] if isinstance(d,list) and d else (d if isinstance(d,dict) else {}); t=d.get('tax_totals') or {}; T=d.get('tax_table') or []; i=t.get('identified') or 0
                C['ok' if T else 'none']+=1
                O.write(json.dumps(dict(run=r,total=t.get('total'),analysed=t.get('analysed'),identified=i,tab=[(x['tax_id'],x['org'],x['total_count'],x.get('self_count',0)) for x in T if x.get('total_count',0)>=max(1,0.003*i)]),ensure_ascii=False)+'\n'); O.flush()
        time.sleep(0.35)
T=[threading.Thread(target=one) for _ in range(N)]; [t.start() for t in T]; [t.join() for t in T]; print(C)
