import gzip,collections,random,json
def rel(x,y):
    a,b=str(x),str(y)
    if a[:-1]==b: return 'lost last digit'
    if b[:-1]==a: return 'extra digit at the end'
    if a[1:]==b: return 'lost first digit'
    if b[1:]==a: return 'extra first digit'
    if len(a)==len(b):
        d=[i for i in range(len(a)) if a[i]!=b[i]]
        if len(d)==1: return 'one digit wrong'
        if len(d)==2 and d[1]==d[0]+1 and a[d[0]]==b[d[1]] and a[d[1]]==b[d[0]]: return 'two digits swapped'
        if len(d)==2 and a[d[0]]==b[d[1]] and a[d[1]]==b[d[0]]: return 'two digits swapped (apart)'
    if len(a)==len(b)+1 and any(a[:i]+a[i+1:]==b for i in range(len(a))): return 'a digit lost inside'
    if len(b)==len(a)+1 and any(b[:i]+b[i+1:]==a for i in range(len(b))): return 'a digit added inside'
P=collections.Counter(); N={}; EX={}
for l in gzip.open('cn.tsv.gz','rt',encoding='utf8'):
    f=l.rstrip('\n').split('\t'); 
    if f[5]=='genus': continue
    k=(f[0][:4],int(f[4]),int(f[1])); P[k]+=1; N[k]=(f[3],f[2],f[5]); EX.setdefault(k,[]); 
    if len(EX[k])<4: EX[k].append((f[0],f[8][:50],f[9],f[10][:20]))
pairs=list(P); print(len(pairs),'different pairs')
real=collections.defaultdict(list)
for k in pairs:
    r=rel(k[1],k[2])
    if r: real[r].append(k)
random.seed(3); ctl=collections.Counter()
for rep in range(20):
    for ar in ('SAME','SAMN'):
        a=[k[1] for k in pairs if k[0]==ar]; b=[k[2] for k in pairs if k[0]==ar]; random.shuffle(b)
        for x,y in zip(a,b):
            r=rel(x,y)
            if r: ctl[r]+=1
for r in real: print(r,len(real[r]),'pairs',sum(P[k] for k in real[r]),'samples | shuffled:',round(ctl[r]/20,1))
for r in ('lost last digit','extra digit at the end','lost first digit','extra first digit','two digits swapped','two digits swapped (apart)','a digit lost inside','a digit added inside','one digit wrong'):
    print('==',r)
    for k in sorted(real[r],key=lambda k:-P[k])[:45 if r!='one digit wrong' else 60]:
        if 0<k[2]-k[1]<1300 and r=='one digit wrong' and k[1] in (1313,28901,256318,1518534,5848,62324,559292): continue
        print('  ',P[k],k[0],N[k][0],k[1],'->',N[k][1],k[2],N[k][2],EX[k][0])
