# RefSeq mitochondria (animals) -> fasta + table
import gzip,re,json
f=gzip.open('DATA/ncbi_mito/mitochondrion.1.genomic.gbff.gz'.replace('DATA/','DATA/'),'rt',encoding='utf8',errors='replace'); out=open('ref/ref.fa','w'); T=[]; r=[]; n=0
def rec(L):
    h={}; i=0; org=None; lin=''; com=''; sec=None; seq=[]; o=False; js=[]
    for l in L:
        if o: seq.append(re.sub(r'[\d\s]','',l)); continue
        if l.startswith('ORIGIN'): o=True; continue
        k=l[:12].strip()
        if k and not l.startswith(' ' *5): sec=k
        elif k and l[:2]=='  ': sec=k
        if l.startswith('VERSION'): h['acc']=l.split()[1]
        elif l.startswith('  ORGANISM'): org=l[12:].strip(); sec='ORG'
        elif sec=='ORG' and l.startswith(' '*12): lin+=' '+l.strip()
        elif l.startswith('COMMENT') or (sec=='COMMENT' and l.startswith(' '*12)): com+=' '+l[12:].strip()
        elif 'PUBMED' in l[:12]: js.append(l.split()[1])
        elif l.startswith('     source'): sec='src'
        m=re.search(r'taxon:(\d+)',l)
        if m and 'taxid' not in h: h['taxid']=m.group(1)
    h.update(org=org,lin=lin,com=com[:260],pm=js[:3],len=sum(map(len,seq))); return h,''.join(seq)
for l in f:
    if l.startswith('//'):
        h,s=rec(r); r=[]
        if 'Metazoa' in h['lin'] and s:
            T.append(h); out.write('>%s\n%s\n'%(h['acc'],s)); n+=1
    else: r.append(l.rstrip('\n'))
json.dump(T,open('ref/ref.json','w')); print(n,T[0],T[-1]['org'])
