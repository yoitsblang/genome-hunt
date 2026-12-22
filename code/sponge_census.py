"""Every glass sponge mitochondrial record at NCBI: how do the deposited proteins translate ATA, AGA, AGG, TGA?"""
import re,sys,time,urllib.request,urllib.parse,collections as C,concurrent.futures as cf
E='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(u,t=70):
    for k in range(5):
        try: return urllib.request.urlopen(u,timeout=t).read().decode('utf8','replace')
        except Exception as e: err=e; time.sleep(2+2*k)
    raise SystemExit('failed '+str(err))
q=urllib.parse.quote('Hexactinellida[organism] AND mitochondrion[filter]'); x=get(E+f'esearch.fcgi?db=nuccore&term={q}&retmax=5000'); ids=re.findall(r'<Id>(\d+)',x); print('records at NCBI',re.search(r'<Count>(\d+)',x)[1],'listed',len(ids),flush=True)
ch=[ids[i:i+150] for i in range(0,len(ids),150)]
def one(c): return get(E+'efetch.fcgi?db=nuccore&rettype=gbwithparts&retmode=text&id='+','.join(c),100)
with cf.ThreadPoolExecutor(2) as p: txt=list(p.map(one,ch))
open('all_hexa.gb','w',encoding='utf8').write('\n'.join(txt)); recs=[r for t in txt for r in t.split('\n//\n') if 'VERSION' in r]; print('fetched',len(recs))
NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]; comp=str.maketrans('ACGTN','TGCAN'); G=C.defaultdict(lambda:[0,0,C.defaultdict(C.Counter),set()]); rows=[]
for r in recs:
    v=re.search(r'VERSION\s+(\S+)',r)[1]; org=re.search(r'ORGANISM\s+(.*)',r)[1]
    if '\nORIGIN' not in r: continue
    seq=re.sub(r'[^a-z]','',r.split('\nORIGIN',1)[1].split('\n',1)[1]).upper(); D=C.defaultdict(C.Counter); tabs=set(); n=0
    for f in re.split(r'\n     (?=\S)',r.split('\nFEATURES',1)[1].split('\nORIGIN',1)[0]):
        tr=re.search(r'/translation="([^"]+)"',f)
        if not f.startswith('CDS ') or not tr: continue
        loc=re.sub(r'\s','',f[3:].split('/',1)[0]); tb=re.search(r'/transl_table=(\d+)',f); cs=int((re.search(r'/codon_start=(\d)',f) or [0,1])[1]); neg=loc.startswith('complement(')
        ps=[(int(m[2]),int(m[3]),bool(m[1])) for m in re.finditer(r'(complement\()?<?(\d+)\.\.>?(\d+)',loc)]
        s=''.join(seq[a-1:b] for a,b,_ in ps).translate(comp)[::-1] if neg else ''.join(seq[a-1:b].translate(comp)[::-1] if c else seq[a-1:b] for a,b,c in ps)
        s=s[cs-1:]; tr=re.sub(r'\s','',tr[1]); tabs.add(tb[1] if tb else '1'); n+=1
        for i,a in enumerate(tr):
            c=s[3*i:3*i+3]
            if i and c in('ATA','AGA','AGG','TGA'): D[c][a]+=1
    if not n: continue
    t='+'.join(sorted(tabs)); g=G[t,'R' if D['AGA']['R']+D['AGG']['R'] else '-','M' if D['ATA']['M']>1 else '-']; g[0]+=1; g[1]+=n; g[3].add(org)
    for c in D:
        for a,k in D[c].items(): g[2][c][a]+=k
    rows.append((v,org,len(seq),n,t,D['AGA']['R']+D['AGG']['R'],D['AGA']['S']+D['AGG']['S'],D['ATA']['M'],D['ATA']['I'],D['TGA']['W']))
print('records with a protein',len(rows)); print('table | AGR as Arg? | ATA as Met? | records | proteins | species | residues')
for k,g in sorted(G.items(),key=lambda z:-z[1][0]): print(k,g[0],g[1],len(g[3]),{c:dict(v.most_common(3)) for c,v in g[2].items()})
open('census.tsv','w',encoding='utf8',newline='').write('accession\torganism\tlength\tproteins\ttable\tAGR_as_Arg\tAGR_as_Ser\tATA_as_Met\tATA_as_Ile\tTGA_as_Trp\n'+''.join('\t'.join(map(str,x))+'\n' for x in rows))
