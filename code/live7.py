import subprocess,re,time
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&rettype=gb&retmode=text&id='
def g(a): 
    x=subprocess.run(['curl','-s','--max-time','90',E+a],capture_output=True,text=True,encoding='utf8').stdout; time.sleep(.5); return x
P={'NC_050338':'MT442054','NC_050344':'MT442069','NC_050343':'MT442067','NC_050339':'MT442056','NC_050342':'MT442062','NC_050340':'MT442058','NC_050341':'MT442060'}
def cds(x): return {(re.search(r'/gene="(.*?)"',c) or ['',''])[1]:(re.search(r'transl_table=(\d+)',c)[1],re.sub(r'\s','',(re.search(r'/translation="([^"]*)"',c,re.S) or ['',''])[1]),(re.search(r'/protein_id="(.*?)"',c) or ['',''])[1]) for c in re.findall(r'\n     CDS  .*?(?=\n     \S|\nORIGIN)',x,re.S)}
seq=lambda x:re.sub(r'[^acgtn]','',x[x.index('\nORIGIN')+8:])
for n,s in P.items():
    a,b=g(n),g(s); A,B=cds(a),cds(b); same=sum(A[k][1]==B[k][1] for k in A if k in B)
    d=sum(u!=v for k in A if k in B and len(A[k][1])==len(B[k][1]) for u,v in zip(A[k][1],B[k][1])); swaps={}
    for k in A:
        if k in B and len(A[k][1])==len(B[k][1]):
            for u,v in zip(A[k][1],B[k][1]):
                if u!=v: swaps[u+'>'+v]=swaps.get(u+'>'+v,0)+1
    print(n,re.search(r'LOCUS.*?(\d\d-\w{3}-\d{4})',a)[1],'tables',{v[0] for v in A.values()},'|',re.search(r'VERSION\s+(\S+)',b)[1],re.search(r'LOCUS.*?(\d\d-\w{3}-\d{4})',b)[1],'tables',{v[0] for v in B.values()},'| same DNA',seq(a)==seq(b),'genes',len(A),len(B),'identical proteins',same,'letters that differ',d,swaps,'protein id',list(B.values())[0][2])
print('--- whole-protein comparison with my corrected file')
F=[x.split('\n',1) for x in open('release/data/corrected_proteins.faa',encoding='utf8').read().split('>')[1:]]; ok=tot=0
for n,s in P.items():
    b=[re.sub(r'\s','',z) for z in re.findall(r'/translation="([^"]*)"',g(s))]; mine=[y.replace('\n','') for h,y in F if h.startswith(n)]
    tot+=len(b); ok+=sum(z in mine for z in b); print(n,'GenBank proteins',len(b),'mine',len(mine),'identical',sum(z in mine for z in b))
print('proteins compared',tot,'identical',ok)
