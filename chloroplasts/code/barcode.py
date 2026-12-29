# independent test: matK/rbcL letters of the NAMED plant, sent in by other teams, against (a) the genome with that name, (b) the plant it looks like
import json,re,sys,time,urllib.request,urllib.parse,os,numpy as np
from fast import num,semi; from chim import tax
U='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(u):
    for k in range(4):
        try: time.sleep(1.1); return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script'}),timeout=60).read().decode('utf8','replace')
        except Exception as e: time.sleep(6*(k+1)); er=e
    return ''
C=str.maketrans('ACGTN','TGCAN'); rd=lambda a:open(f'gb/{a}.fa').read().split('\n',1)[1].replace('\n','').upper()
def best(q,G):   # share of equal letters of q (400-1600 letters) in genome G, both strands
    out=0
    for t in (G+G[:3000],(G+G[:3000]).translate(C)[::-1]):
        h={}
        for i in range(0,len(q)-14,7):
            p=t.find(q[i:i+14])
            while p>=0: h[(p-i)//50]=h.get((p-i)//50,0)+1; p=t.find(q[i:i+14],p+1)
        for d,n in sorted(h.items(),key=lambda x:-x[1])[:2]:
            a=max(d*50-60,0); out=max(out,1-semi(num(q),num(t[a:a+len(q)+220]))/len(q))
    return out
def fetch(org,n=12):
    p='bar/'+org.replace(' ','_')+'.fa'
    if os.path.exists(p): return open(p).read()
    r=[]
    for ge in ('matK','rbcL'):
        t=f'"{org}"[Organism] AND {ge}[All Fields] AND 400:3000[SLEN] AND plastid[filter]'; x=get(U+'esearch.fcgi?db=nuccore&retmax=%d&retmode=json&term='%n+urllib.parse.quote(t))
        try: ids=json.loads(x)['esearchresult']['idlist']
        except Exception: ids=[]
        if ids: r.append(get(U+'efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id='+','.join(ids)))
    os.makedirs('bar',exist_ok=True); open(p,'w').write('\n'.join(r)); return '\n'.join(r)
if __name__=='__main__':
    J=json.load(open('judge.json')); N={x[0]:x for n in (1,2,3) for x in json.load(open(f'names_{n}.json'))}; W=[x for x in J if x['home']<.06 and x['share']>=.3 and (x['lev']==sys.argv[1])]; W.sort(key=lambda x:-x['share']); R=[]
    for x in W:
        sp=tax(N[x['c']])[0]; fa=fetch(sp); A=rd(x['c']);B=rd(x['like']); v=[]
        for e in fa.split('>')[1:]:
            h,s=e.split('\n',1); s=re.sub(r'[^A-Z]','',s.upper()).strip('N')
            if not 400<=len(s)<=3000: continue
            s=s[:1500]; g='matK' if re.search('matk|maturase',h,re.I) else 'rbcL' if 'rbcL' in h else '?'; v.append((round(best(s,A)*100,1),round(best(s,B)*100,1),g,h.split()[0]))
        R.append(dict(c=x['c'],sp=sp,like=x['likename'],v=v)); a=[q[0] for q in v]; print(x['c'],sp,'~',x['likename'],'| records',len(v),'| match of the named plant\'s own genes to this genome: median %s max %s'%((np.median(a).round(1),max(a)) if a else ('-','-')),v[:6],flush=True); json.dump(R,open(f'barcode_{sys.argv[1]}.json','w'))
