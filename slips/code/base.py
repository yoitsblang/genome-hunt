# third pass: inside one submitter and day, chains of 3 or more numbers that were handed out at least a year earlier, 2 or more genera; then: do titles, names or notes mention the label?
import numpy as np,pickle,json,re,collections,time,gzip
t0=time.time(); DT=np.dtype([('ar','u1'),('num','i8'),('tax','i4'),('day','i4'),('own','u4'),('lat','f4'),('lon','f4'),('cy','i2'),('cmd','u4'),('host','i4'),('off','i8')])
M=np.memmap('samples.bin',DT,'r'); ar=np.array(M['ar']); num=np.array(M['num']); tax=np.array(M['tax']); day=np.array(M['day']); own=np.array(M['own'])
par,rank,mer,sci,n2t,com=pickle.load(open('../stow/size/tax/names.pkl','rb')); del n2t,com
def up(t,w):
    k=0; t=mer.get(t,t)
    while t not in (None,1) and k<60:
        if rank.get(t)==w: return t
        t=par.get(t); k+=1
mo=day//100; mx={}; run=0
for m in np.unique(mo):
    if m<200001: continue
    x=tax[mo==m]; run=max(run,int(np.percentile(x,99.5))) if len(x)>200 else run; mx[int(m)]=run
def top(d,back=1):
    m=d//100-100*back; k=[v for q,v in mx.items() if q<=m]; return k[-1] if k else 0
o=np.lexsort((tax,own,day,ar)); d=np.diff(tax[o].astype('i8')); same=(np.diff(ar[o].astype('i4'))==0)&(np.diff(day[o])==0)&(own[o][1:]==own[o][:-1])
br=np.flatnonzero(~(same&((d==0)|(d==1))))+1; st=np.r_[0,br]; en=np.r_[br,len(o)]; dist=np.r_[0,np.cumsum(same&(d==1))]; u=dist[en-1]-dist[st]+1; S=[]
for i in np.flatnonzero(u>=3):
    ix=o[st[i]:en[i]]; ts,cn=np.unique(tax[ix],return_counts=True); dd=int(day[ix[0]])
    if ts[-1]>=top(dd): continue
    G={up(int(t),'genus') or ('x%d'%(up(int(t),'family') or t)) for t in ts}
    if len(G)<2: continue
    S.append(dict(ar=int(ar[ix[0]]),day=dd,t0=int(ts[0]),t1=int(ts[-1]),kinds=len(ts),n=len(ix),gen=len(G),big=int(ts[cn.argmax()]),nbig=int(cn.max()),names=[sci.get(int(t),'?') for t in ts[:60]],_ix=ix))
print(len(S),'chains',round(time.time()-t0),flush=True); want={}
for i,c in enumerate(S):
    ix=c.pop('_ix')
    # keep at most 400 per kind
    t=tax[ix]; 
    for v in np.unique(t):
        for j in ix[t==v][:60]: want[(int(ar[j]),int(num[j]))]=i
A={'SAMN':0,'SAME':1,'SAMD':2}; T=collections.defaultdict(list)
for l in gzip.open('samples.tsv.gz','rt',encoding='utf8',errors='replace'):
    a=l[:20].split('\t',1)[0]; q=A.get(a[:4])
    if q is None: continue
    try: n=int(re.sub(r'\D','',a))
    except: continue
    i=want.get((q,n))
    if i is not None: f=l.rstrip('\n').split('\t'); T[i].append((a,int(f[1]),f[2],f[3],f[6],f[5],f[7][:240]))
for i,c in enumerate(S):
    r=sorted(T[i],key=lambda x:(len(x[0]),x[0])); by=collections.defaultdict(list)
    for x in r:
        w=x[2].replace('[','').replace(']','').split()[0].lower(); by[x[1]].append(w in (x[3]+' '+x[4]+' '+x[6]).lower())
    c['mention']=round(sum(any(v) for v in by.values())/max(1,len(by)),2); c['rows']=r
json.dump(S,open('base.json','w',encoding='utf8'),ensure_ascii=False); Z=[c for c in S if c['mention']<=0.4]; Z.sort(key=lambda c:(c['ar'],c['day'])); print(len(Z),'with labels the titles do not mention',round(time.time()-t0))
for c in Z:
    r=c['rows']; print(c['mention'],'k',c['kinds'],'n',c['n'],'g',c['gen'],c['day'],c['t0'],c['t1'],'big',c['big'],c['nbig'],r[0][0],r[0][5][:12],'|',' / '.join(x[:18] for x in c['names'][:3]),'|',r[0][3][:26],'|',r[-1][3][:26],'|',r[0][4][:12])
