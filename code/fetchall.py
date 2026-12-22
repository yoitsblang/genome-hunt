"""Chunked, resumable downloader. list file: DEST<space>URL per line, in priority order. usage: fetchall.py list.txt workers"""
import sys,os,subprocess,threading,queue,time,json
L=[l.split() for l in open(sys.argv[1]) if l.strip()]; W=int(sys.argv[2]); CH=32<<20; Q=queue.Queue(); lock=threading.Lock(); st={}
def size(u):
    for t in range(5):
        r=subprocess.run(['curl','-sI','--max-time','60',u],capture_output=True,text=True).stdout.lower()
        n=[l.split(':')[1].strip() for l in r.split('\n') if l.startswith('content-length:')]
        if n and int(n[-1])>1000: return int(n[-1])
        time.sleep(3)
for d,u in L:
    if os.path.exists(d): continue
    n=size(u)
    if not n: print('no size',u,flush=True); continue
    p=d+'.part'; j=d+'.done'; done=set(json.load(open(j))) if os.path.exists(j) and os.path.exists(p) else set()
    if not os.path.exists(p):
        with open(p,'wb') as f: f.truncate(n)
        # reuse pieces from the first downloader
        for x,o in((d+'.a',0),(d+'.b',n//2)):
            if os.path.exists(x) and x.endswith('.a'):
                k=os.path.getsize(x)//CH
                with open(x,'rb') as a,open(p,'r+b') as f:
                    for i in range(k): f.write(a.read(CH)); done.add(i)
    st[d]=[done,(n+CH-1)//CH]
    for i in range((n+CH-1)//CH):
        if i not in done: Q.put((d,u,i,n))
print('chunks to fetch',Q.qsize(),flush=True)
def work():
    while True:
        try: d,u,i,n=Q.get_nowait()
        except queue.Empty: return
        a,b=i*CH,min(n,(i+1)*CH)-1; ok=False
        for t in range(8):
            r=subprocess.run(['curl','-s','--max-time','240','--speed-limit','20000','--speed-time','20','-r',f'{a}-{b}',u],capture_output=True).stdout
            if len(r)==b-a+1: ok=True; break
            time.sleep(1+t)
        if not ok: print('gave up',d,i,flush=True); continue
        with lock:
            with open(d+'.part','r+b') as f: f.seek(a); f.write(r)
            st[d][0].add(i); json.dump(sorted(st[d][0]),open(d+'.done','w'))
            if len(st[d][0])==st[d][1]:
                os.rename(d+'.part',d); os.remove(d+'.done'); [os.remove(d+x) for x in('.a','.b') if os.path.exists(d+x)]; print('done',d,time.strftime('%H:%M'),flush=True)
T=[threading.Thread(target=work) for _ in range(W)]; [t.start() for t in T]; [t.join() for t in T]
