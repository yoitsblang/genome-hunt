# decisive test: other complete chloroplast genomes of the SAME species from other teams: do they carry the foreign piece?
import json,re,os,time,urllib.request,urllib.parse,numpy as np
from mc2lib import loc
U='https://eutils.ncbi.nlm.nih.gov/entrez/eutils/'
def get(u):
    for k in range(4):
        try: time.sleep(1.2); return urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script'}),timeout=90).read().decode('utf8','replace')
        except Exception as e: time.sleep(8*(k+1))
    return ''
rd=lambda a:open(f'gb/{a}.fa').read().split('\n',1)[1].replace('\n','').upper()
N={x[0]:x for n in (1,2,3) for x in json.load(open(f'names_{n}.json'))}
P=[('NC_046827.1',54576,84000,'NC_053839.1'),('NC_084257.1',14418,27495,'NC_000932.1'),('NC_042719.1',4345,11365,'NC_033355.1'),('NC_041279.1',105591,112985,'NC_029962.1'),('NC_040935.1',109730,117530,'NC_077622.1'),('NC_069066.1',114467,131329,'NC_044844.1'),('NC_024560.1',124016,129826,'NC_027674.1'),('NC_024560.1',35500,43000,'NC_027674.1'),('NC_037903.1',98000,107000,'NC_081467.1'),('NC_059880.1',60000,100000,'NC_068135.1'),('NC_028429.1',56670,57372,None),('NC_053700.1',53088,54737,'NC_050358.1'),('NC_045041.1',110606,111890,'NC_046695.1'),('NC_034295.1',33411,36077,'NC_028617.1'),('NC_028349.1',35200,37976,'NC_028170.1'),('NC_032721.1',23108,24804,'NC_033871.1'),('NC_060408.1',54469,55194,'NC_041294.1'),('NC_053375.1',96585,98207,'NC_037760.1'),('NC_031445.1',18347,19027,'NC_056976.1'),('NC_080315.1',82720,83256,'NC_022135.1'),('NC_049025.1',51868,52663,'NC_046451.1'),('NC_034910.1',52901,53973,'NC_028617.1'),('NC_012224.1',76,969,'NC_016670.1'),('NC_046854.1',118132,120759,'NC_038102.1'),('NC_067950.1',32029,33494,'NC_045303.1'),('NC_060552.1',19001,19781,'NC_061940.1'),('NC_035516.1',53242,53494,'NC_070088.1')]
M=json.load(open('micro2.json')); don={r['g']:r['don'][0][0] for r in M}; os.makedirs('sec',exist_ok=True); out=[]; idd=lambda p,t:round(float(np.mean([loc(p[i:i+300],t)[0] for i in range(0,max(len(p)-299,1),300)]))*100,1)
for c,a,b,d in P:
    sp=' '.join(N[c][1].replace('[','').replace(']','').split()[:2]); f='sec/'+sp.replace(' ','_')+'.fa'; own=N[c][4]
    if not os.path.exists(f):
        x=get(U+'esearch.fcgi?db=nuccore&retmax=12&retmode=json&term='+urllib.parse.quote(f'"{sp}"[Organism] AND 90000:220000[SLEN] AND (chloroplast[filter] OR plastid[filter])'))
        try: ids=json.loads(x)['esearchresult']['idlist']
        except Exception: ids=[]
        t=get(U+'efetch.fcgi?db=nuccore&rettype=fasta&retmode=text&id='+','.join(ids[:8])) if ids else ''; open(f,'w').write(t)
    s=rd(c); p=s[a:b]; D=rd(d) if d else rd(don[c]); r=[]
    for e in open(f).read().split('>')[1:]:
        h,q=e.split('\n',1); q=re.sub(r'\s','',q).upper(); acc=h.split()[0]
        if acc.split('.')[0]==own or acc==c or len(q)<90000: continue
        fl=loc(s[max(a-600,0):max(a-100,1)] if a>700 else s[b+200:b+700],q)[0]; r.append((acc,h[len(acc)+1:][:46],len(q),idd(p,q),round(fl*100,1)))
    print('##',c,own,sp,f'{b-a} letters | donor',N[d][1] if d else don[c],idd(p,D),'| other genomes of the species: (piece identity, neighbour identity)',r if r else 'none',flush=True); out.append(dict(c=c,own=own,sp=sp,a=a,b=b,donor=d or don[c],donid=idd(p,D),others=r)); json.dump(out,open('second.json','w'))
