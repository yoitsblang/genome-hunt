import csv,collections,statistics as st,random,re
A={}
for x in('ancientmetagenome-environmental','ancientmetagenome-hostassociated','ancientsinglegenome-hostassociated'):
    for r in csv.DictReader(open(f'amd/{x}_libraries.tsv',encoding='utf8'),delimiter='\t'):
        for a in re.split('[;,]',r['archive_data_accession']): A[a.strip()]=(x.split('-')[0][7:],r['project_name'],r['sample_name'])
print('runs on the list',len(A))
H=collections.defaultdict(lambda:collections.defaultdict(dict)); BS={}
for v in '12':
    f=open(f'res/bone_v{v}.tsv',encoding='utf8',errors='replace'); next(f)
    for l in f:
        p=l.rstrip('\n').split('\t')
        if len(p)<7: continue
        a,b=p[0].split('x'); H[a][int(b)][p[1]]=float(p[3])
def sh(a,x,y,cut=20,mn=5):
    o=[]
    for i,d in H[a].items():
        if x<=i<y:
            r=[k for k,c in d.items() if c>=cut]
            if len(r)>=mn: o.append((sum(k in A for k in r)/len(r),len(r),i))
    return o
def rank(X,Y,n=20000):
    d=st.mean(X)-st.mean(Y); Z=X+Y; k=0; rg=random.Random(5)
    for _ in range(n):
        rg.shuffle(Z); k+=st.mean(Z[:len(X)])-st.mean(Z[len(X):])>=d
    return (k+1)/(n+1)
S=sh('SR',0,10**9)
for nm,a,x,y in(('Finsch duck, bacterial part','PQ723595',15500,19300),('Scarlett duck, bacterial part','PQ723602',13200,14600),('North Island goose, bacterial part','PQ723619',15660,17340),('"wood frog"','PV748171',0,99999),('soil species S. roseum','SR',0,10**9)):
    o=sh(a,x,y); 
    if not o: print(nm,'no tiles'); continue
    q=[s for s,_,_ in o]; print(f"{nm}: tiles {len(o)}, runs {sum(n for _,n,_ in o)}, on the list {sum(round(s*n) for s,n,_ in o)}, median share {st.median(q):.3f}, mean {st.mean(q):.3f}, p {rank(q,[s for s,_,_ in S]) if a!='SR' else 1:.5f}")
C=collections.Counter()
for i,d in H['PQ723595'].items():
    if 15500<=i<19300:
        for k,c in d.items():
            if c>=20 and k in A: C[A[k][:2]]+=1
print(C.most_common(25))
print([(i,round(s,2),n) for s,n,i in sorted(sh('PQ723595',15500,19300),key=lambda t:t[2])])
