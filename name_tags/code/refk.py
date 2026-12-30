import json,re,gzip,numpy as np,collections,time
src=open('bc1.py',encoding='utf8').read(); a,b=src.index('import numpy'),src.index('W=[];G=[];M=[]'); exec(src[a:b]); buf=np.zeros(400000,np.uint32)
sp2=lambda x:' '.join(x.replace('cf. ','').replace('aff. ','').split()[:2])
F=json.load(open('ref/flag.json')); R={r['acc']:r for r in json.load(open('ref/ref.json'))}; want=set()
for o in F: want|={sp2(o[2]),sp2(o[5])}
S=collections.defaultdict(list)
def recs():
    h=None; p=[]
    for l in gzip.open('midori_uniq.fa.gz','rt'):
        if l[0]=='>':
            if h: yield h,''.join(p)
            h=l[1:].strip(); p=[]
        else: p.append(l.strip())
    yield h,''.join(p)
def wd(s): n=words(T[np.frombuffer(s.encode(),np.uint8)],buf); return np.unique(buf[:n]).copy()
for h,l in recs():
    m=re.search(r's:(.*)_(\d+);?$',h)
    if m and sp2(m[1]) in want:
        w=wd(l)
        if len(w)>=60: S[sp2(m[1])].append((h.split('.')[0],w))
Q={}
for e in open('ref/ref.fa').read().split('>')[1:]:
    h,s=e.split('\n',1)
    if any(h==o[1] for o in F): Q[h]=wd(s.replace('\n',''))
def sh(a,b): return len(np.intersect1d(a,b,assume_unique=True))/len(a)
bat=lambda ac: re.match(r'[A-Z]+_?\d{0,3}',ac)[0]
out=[]
for o in F:
    a=o[1]; m=re.search(r'(?:identical to|derived from) ([A-Z]+_?\d+)',R[a]['com']); sac=m.group(1) if m else ''; own=[x for x in S[sp2(o[2])] if x[0]!=sac]; oth=[x for x in S[sp2(o[5])] if x[0]!=sac]
    vo=[sh(x[1],Q[a]) for x in own]; vt=[sh(x[1],Q[a]) for x in oth]; near=[x for x,v in zip(oth,vt) if v>=.7]; half=np.mean([v>=.5 for v in vt]) if vt else 0
    g=False; sub=own[:60]
    for i in range(len(sub)):
        for j in range(i):
            if bat(sub[i][0])!=bat(sub[j][0]) and sh(sub[i][1],sub[j][1])>=.5: g=True; break
        if g: break
    A=len(own)>=3 and len({bat(x[0]) for x in own})>=2 and max(vo)<.5; B=len(near)>=3 and len({bat(x[0]) for x in near})>=2; Cc=half>=.5
    out.append(dict(acc=a,src=sac,org=o[2],lvl=o[0],oth=o[5],fam=o[6],nown=len(own),ownbest=round(max(vo),2) if vo else None,noth=len(oth),near=len(near),half=round(float(half),2),a=A,b=B,c=bool(Cc),d=g,firm4=bool(A and B and Cc and g),pm=R[a]['pm']))
json.dump(out,open('ref/k.json','w'),indent=0); print(collections.Counter((x['lvl'],x['firm4']) for x in out))
for x in out:
    if x['lvl']!='genus same' and not x['firm4']: print(x['lvl'][:6],x['acc'],x['org'],'/',x['oth'],x['nown'],x['near'],x['noth'],x['half'],''.join('YN'[0 if x[k] else 1] for k in 'abcd'))
