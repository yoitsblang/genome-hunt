import gzip,re,collections,json,sys
NUM=re.compile(r'^\s*([-+]?\d+(?:\.\d+)?)\s*°?\s*([NSns]?)[\s,;/]+([-+]?\d+(?:\.\d+)?)\s*°?\s*([EWew]?)\s*$'); YR=re.compile(r'(?<!\d)(\d{4})(?!\d)')
bad=[];fut=[];n=ll=yy=0; st=collections.Counter(); rows=[]; cur=None
def flush():
    global cur
    if cur and len(cur['r'])>=5: rows.append(cur)
    cur=None
def p(s):
    m=NUM.match(s)
    if not m: return None
    a,b=float(m[1]),float(m[3])
    if m[2] in 'Ss' and m[2]: a=-a
    if m[4] in 'Ww' and m[4]: b=-b
    return a,b
prev=None
with gzip.open('samples.tsv.gz','rb') as f:
    for l in f:
        c=l.decode('utf8','replace').rstrip('\n').split('\t'); n+=1
        if len(c)<11: st['short']+=1; continue
        acc,geo,ld,cd,d=c[0],c[10],c[8],c[9],c[4]
        q=p(ld) if ld[:1].isdigit() or ld[:1] in '-+' else None
        if q:
            ll+=1
            if abs(q[0])>90 or abs(q[1])>180: bad.append([acc,q[0],q[1],geo,cd,d,c[2],c[3],c[5]])
        if cd[:1].isdigit():
            Y=[int(y) for y in YR.findall(cd)]
            if Y:
                yy+=1; y=min(Y)
                if d[:4].isdigit() and y>int(d[:4]) and y>=2000: fut.append([acc,y,cd,geo,ld,d,c[2],c[3],c[5]])
        m=int(re.sub(r'\D','',acc) or 0); pre=acc[:5]
        if q:
            ok=False
            if cur and prev and prev[0]==pre and m==prev[1]+1 and geo==cur['geo']:
                da=round(q[0]-prev[2][0],5); db=round(q[1]-prev[2][1],5)
                if cur['s'] is None and (abs(da),abs(db)) in((1,0),(0,1),(1,1)): cur['s']=(da,db)
                if cur['s'] and abs(da-cur['s'][0])<2e-5 and abs(db-cur['s'][1])<2e-5: cur['r'].append([acc,q[0],q[1],cd,d,c[2],c[3],c[5]]); ok=True
            if not ok:
                last=cur['r'][-1] if cur else None
                flush(); cur=dict(geo=geo,s=None,r=[[acc,q[0],q[1],cd,d,c[2],c[3],c[5]]])
                if last and prev and prev[0]==pre and m==prev[1]+1 and False: pass
        else: flush()
        prev=(pre,m,q or (999,999))
        if n%10000000==0: print(n,ll,yy,len(bad),len(fut),len(rows),flush=True)
flush(); json.dump(dict(n=n,ll=ll,yy=yy,bad=bad,fut=fut,rows=rows),open('geo.json','w',encoding='utf8'),ensure_ascii=False)
print(n,'records; with place',ll,'with year',yy,'| impossible place',len(bad),'| future year',len(fut),'| place rows',len(rows),sum(len(r['r']) for r in rows),st)
