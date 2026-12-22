"""Jenufa chloroplasts: are the deposited proteins cut short at TGA, or do CDS features simply skip it? Compares both species gene by gene."""
import re,collections as C
D='F:/GenomeHunt/data/'; comp=str.maketrans('ACGT','TGCA'); N='TCAG'; COD=[a+b+c for a in N for b in N for c in N]; T1=dict(zip(COD,'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'))
def rd(a):
    t=open(f'{D}jenufa_{a}.gb',encoding='utf8').read(); s=re.sub(r'[\s\d/]','',t.split('\nORIGIN',1)[1].split('\n',1)[1]).upper(); O={}
    for k,b in re.findall(r'\n     (\w+) +((?:.|\n)*?)(?=\n     \w|\Z)',t.split('\nFEATURES')[1].split('\nORIGIN')[0]):
        if k!='CDS': continue
        l=re.sub(r'\s','',b.split('/',1)[0]); g=(re.search(r'/gene="([^"]+)',b) or [0,'?'])[1]
        P=[(int(m[2]),int(m[3]),bool(m[1]) or l.startswith('complement(')) for m in re.finditer(r'(complement\()?<?(\d+)\.\.>?(\d+)',l)]
        q=''
        if l.startswith('complement('): q=''.join(s[a-1:b] for a,b,_ in P).translate(comp)[::-1]
        else: q=''.join(s[a-1:b].translate(comp)[::-1] if r else s[a-1:b] for a,b,r in P)
        x=(P[-1][1] if not P[-1][2] else P[0][0]) ; dn=s[P[-1][1]:P[-1][1]+900] if not P[-1][2] else s[max(0,P[0][0]-901):P[0][0]-1].translate(comp)[::-1]
        ext=0; seq2=[]
        for i in range(0,len(dn)-2,3):
            c=dn[i:i+3]
            if c in('TAA','TAG'): break
            ext+=1
        O.setdefault(g,(len(q)//3,q[-3:],ext,sum(q[i:i+3]=='TGA' for i in range(0,len(q)-3,3)),len(re.sub(r'\s','',(re.search(r'/translation="([^"]+)',b) or [0,''])[1])),len(P),q))
    return O
A,B=rd('NC_028582.1'),rd('NC_028581.1')
for nm,X in(('J. minuta',A),('J. perforata',B)):
    print(nm,'CDS',len(X),'stop codons used',dict(C.Counter(v[1] for v in X.values())),'TGA inside a CDS',{g:v[3] for g,v in X.items() if v[3]},'genes ending in TGA:',{g:(v[0],'could run on',v[2]) for g,v in X.items() if v[1]=='TGA'})
    print('   TGG use',sum(sum(v[6][i:i+3]=='TGG' for i in range(0,len(v[6])-3,3)) for v in X.values()))
print('genes whose length differs by 5% or more:',{g:(A[g][0],B[g][0],A[g][1],B[g][1]) for g in A if g in B and abs(A[g][0]-B[g][0])>.05*max(A[g][0],B[g][0])}); print('only in one',sorted(set(A)-set(B)),sorted(set(B)-set(A)))
print('--- what the deposited protein shows at each in-frame TGA')
for a in('NC_028582.1','KT625414.1','NC_046780.1'):
    try: t=open(f'{D}jenufa_{a}.gb',encoding='utf8').read()
    except OSError: continue
    s=re.sub(r'[\s\d/]','',t.split('\nORIGIN',1)[1].split('\n',1)[1]).upper(); W=C.Counter(); G=C.defaultdict(C.Counter); mis=C.Counter(); ex=[]
    for k,b in re.findall(r'\n     (\w+) +((?:.|\n)*?)(?=\n     \w|\Z)',t.split('\nFEATURES')[1].split('\nORIGIN')[0]):
        if k!='CDS' or '/translation' not in b: continue
        l=re.sub(r'\s','',b.split('/',1)[0]); g=(re.search(r'/gene="([^"]+)',b) or [0,'?'])[1]; whole=l.startswith('complement(')
        P=[(int(m[2]),int(m[3]),bool(m[1])) for m in re.finditer(r'(complement\()?<?(\d+)\.\.>?(\d+)',l[11:] if whole else l)]
        q=''.join(s[x-1:y].translate(comp)[::-1] if r else s[x-1:y] for x,y,r in P); q=(''.join(s[x-1:y] for x,y,_ in P)).translate(comp)[::-1] if whole else q
        p=re.sub(r'\s','',re.search(r'/translation="([^"]+)',b)[1]); q=q[int((re.search(r'/codon_start=(\d)',b) or [0,1])[1])-1:]
        for i,z in enumerate(p):
            c=q[3*i:3*i+3]
            if c=='TGA': W[z]+=1; G[g][z]+=1
            elif i and T1.get(c)!=z: mis[g]+=1
        if any(q[3*i:3*i+3]=='TGA' for i in range(len(p))) and len(ex)<2: ex.append(re.sub(r'\s+',' ',b.split('/translation')[0])[:400])
    print(a,'listed',set(re.findall(r'/transl_table=(\d+)',t)),'TGA shown as',dict(W),'genes',len(G),{g:dict(v) for g,v in G.items()},'| other mismatches',dict(mis)); [print('     ',e) for e in ex]
