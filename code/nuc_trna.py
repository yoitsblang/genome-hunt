"""N. simplex: codon use in the known genes, and which tRNA the CTG-reading tRNA resembles (body only: anticodon and CCA left out)."""
import re,collections as C,itertools
t=open('F:/GenomeHunt/data/nuclearia_live.gb',encoding='utf8').read(); comp=str.maketrans('ACGT','TGCA')
s=re.sub(r'[\s\d]','',t.split('\nORIGIN',1)[1].split('\n',1)[1].split('//')[0]).upper(); ft=t.split('\nFEATURES')[1].split('\nORIGIN')[0]
feats=re.findall(r'\n     (\w+) +((?:.|\n)*?)(?=\n     \w|\Z)',ft); U=C.Counter(); where=C.defaultdict(list); hyp=C.Counter()
def pull(l):
    n=[(int(a),int(b)) for a,b in re.findall(r'(\d+)\.\.>?(\d+)',l)]; q=''.join(s[a-1:b] for a,b in n); return q.translate(comp)[::-1] if 'complement' in l else q
for k,b in feats:
    if k!='CDS': continue
    l=re.sub(r'\s','',b.split('/',1)[0]); g=(re.search(r'/gene="([^"]+)',b) or [0,'?'])[1]; pr=re.sub(r'\s+',' ',(re.search(r'/product="([^"]+)',b) or [0,''])[1]); q=pull(l)
    core=bool(re.match(r'(cox\d|cob|cytb|nad\d+l?|nd\d+l?|atp\d|rp[sl]\d+|tatc)$',g.lower())); u=C.Counter(q[i:i+3] for i in range(3,len(q)-3,3)); (U if core else hyp).update(u)
    if core: where[g].append((len(q)//3,u['CTG']))
print('core genes',{g:v for g,v in where.items()}); print('core codon use',{c:U[c] for c in('CTG','CTA','CTT','CTC','TTA','TTG','ATG','ATA','ATT','ATC','AAG','AAA','TGA','TGG')},'total',sum(U.values())); print('other ORFs (introns, unknown)',{c:hyp[c] for c in('CTG','CTA','CTT','CTC','TTA','TTG','ATG')},sum(hyp.values()))
T=[]
for k,b in feats:
    if k=='tRNA':
        q=pull(re.sub(r'\s','',b.split('/',1)[0])); ac=re.search(r'seq:(\w+)',b)[1].upper(); T.append((re.search(r'/product="tRNA-(\w+)',b)[1],ac,q))
def body(q,ac):  # drop the 7-base anticodon loop
    i=min((m.start() for m in re.finditer(ac,q)),key=lambda i:abs(i-33)); return q[:i-2],q[i+5:]
def nw(a,b):
    M=[[0]*(len(b)+1) for _ in range(len(a)+1)]; I=[[0]*(len(b)+1) for _ in a+'x']
    for i in range(len(a)+1): M[i][0]=-2*i
    for j in range(len(b)+1): M[0][j]=-2*j
    for i in range(1,len(a)+1):
        for j in range(1,len(b)+1):
            e=a[i-1]==b[j-1]; M[i][j],I[i][j]=max((M[i-1][j-1]+(1 if e else -1),I[i-1][j-1]+e),(M[i-1][j]-2,I[i-1][j]),(M[i][j-1]-2,I[i][j-1]))
    return I[-1][-1]
L=[x for x in T if x[1]=='CAG'][0]
def sim(x,y): a,b=body(x[2],x[1]),body(y[2],y[1]); n=nw(a[0],b[0])+nw(a[1],b[1]); return n/max(len(a[0])+len(a[1]),len(b[0])+len(b[1]))
print('CAG tRNA against the others:'); [print('  ',f'{v:.2f}',*x[:2]) for v,x in sorted(((sim(L,x),x) for x in T if x is not L),reverse=True)[:8]]
al=sorted((sim(a,b),a[0]+a[1],b[0]+b[1]) for a,b in itertools.combinations(T,2)); print('all pairs: median %.2f'%al[len(al)//2][0],'top',[(round(v,2),a,b) for v,a,b in al[-6:]][::-1])
for x in T:
    if x[1] in('CAG','CAT','TAA','GAG'): a,b=body(x[2],x[1]); print(x[0],x[1],a,'['+x[2][len(a):len(x[2])-len(b)]+']',b)
