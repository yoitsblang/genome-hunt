"""Gene-level test of each GenBank record: re-read its coding sequences, count residues that change under table 4, and see where ATA and CTN fall on conserved positions."""
import re,sys,pickle,csv,collections as C
pre=open('work/tools/relatives.py').read().split("seqs={};")[0]; sys.argv=['x']; exec(pre.replace('@njit(cache=True)','@njit'))
lut={c:i for i,c in enumerate(COD)}; tr=np.array([AA.find(x) if x!='*' else 20 for x in STD]+[20])
for c in('TGA','ATA','AGA','AGG','AAA','AAG','CTG','CTA','CTT','CTC','TAA','TAG'): tr[COD.index(c)]=20
GEN=('cox1','cox2','cox3','cob','nad1','nad4','nad5','atp6','atp9','nad3','nad2'); Tt=str.maketrans('ACGTN','TGCAN'); T4=dict(zip(COD,STD)); T4['TGA']='W'
T3=dict(T4); T3['ATA']='M'
for x in('CTT','CTC','CTA','CTG'): T3[x]='T'
D,M=pickle.load(open('work/data/gb_yeast_t3.pkl','rb')); PR={f:np.concatenate([2*np.log2(res[f]['p']/BG),-np.ones((len(res[f]['p']),1))],1).astype(np.float32) for f in GEN}
def cut(d,loc):
    comp=loc.startswith('complement('); s=''; L=len(d['seq'])
    if re.search(r'[A-Z]\w*\.\d+:',loc): return None
    for a,b,e in re.findall(r'(\d+)(?:\.\.[<>]?(\d+)())?',loc): s+=d['seq'][int(a)-1:int(b or a)]
    if comp: s=s.translate(Tt)[::-1]
    elif 'complement(' in loc: return None
    return s
out=[]; bad=0
for n,d in enumerate(D):
    c=C.Counter(); w=aa=np_=0; pc=0
    for g,t,a,loc in d['cds']:
        if t!=3 or not a: continue
        s=cut(d,loc)
        if not s: bad+=1; continue
        best=None
        for off in range(3):
            q=''.join(T3.get(s[k:k+3],'X') for k in range(off,len(s)-2,3))
            z=sum(x==y for x,y in zip(q,a))
            if best is None or z>best[0]: best=(z,off)
        if best[0]<.9*len(a): bad+=1; continue
        off=best[1]; cd=[s[k:k+3] for k in range(off,len(s)-2,3)][:len(a)]; k0=sum((x=='ATA' or x in('CTT','CTC','CTA','CTG')) and y==T3[x] and i>0 for i,(x,y) in enumerate(zip(cd,a)))
        w+=k0; aa+=len(a); np_+=1; pc+=k0>0
        ix=np.array([lut.get(x,64) for x in cd]); qq=tr[ix]; bb=(0,)
        if len(qq)<25: continue
        for f in GEN:
            b,ou=local(PR[f],qq,12.,1.)
            if b>bb[0]: bb=(float(b),f,ou.copy())
        if bb[0]<60: continue
        p=res[bb[1]]['p']
        for i in np.nonzero(bb[2]>=0)[0]:
            j=bb[2][i]; x=cd[i]
            if p[j].max()>.6 and (x=='ATA' or x[:2]=='CT'): c['ATA' if x=='ATA' else 'CTN',AA[p[j].argmax()]]+=1
    m=M.get(d['taxid'],('?',''))
    out.append(dict(accession=d['acc'],organism=d['org'],taxid=d['taxid'],date=d['date'],length=d['length'],taxonomy_code=m[0],proteins=np_,proteins_changed=pc,residues=aa,wrong_residues=w,ATA_Met=c['ATA','M'],ATA_Ile=c['ATA','I'],ATA_Leu=c['ATA','L'],CTN_Thr=c['CTN','T'],CTN_Leu=c['CTN','L'],family=next((x for x in m[1].split('; ') if x.endswith('aceae')),'')))
pickle.dump(out,open('work/data/gb_yeast_res.pkl','wb'))
def show(nm,R): 
    s=lambda k:sum(r[k] for r in R); print('%-34s records %d species %d proteins %d changed %d residues %d wrong %d (%.1f%%) | ATA M/I/L %d/%d/%d | CTN T/L %d/%d'%(nm,len(R),len({r['organism'] for r in R}),s('proteins'),s('proteins_changed'),s('residues'),s('wrong_residues'),100*s('wrong_residues')/max(1,s('residues')),s('ATA_Met'),s('ATA_Ile'),s('ATA_Leu'),s('CTN_Thr'),s('CTN_Leu')))
print('unreadable CDS',bad); G=[r for r in out if not r['accession'].startswith('NC_')]
show('GenBank, taxonomy says 4',[r for r in G if r['taxonomy_code']=='4']); show('GenBank, taxonomy says 3',[r for r in G if r['taxonomy_code']=='3']); show('taxonomy says 1',[r for r in out if r['taxonomy_code']=='1'])
for f in sorted({r['family'] for r in out}):
    for t in('3','4'): 
        R=[r for r in G if r['family']==f and r['taxonomy_code']==t]; R and show(f+' tax'+t,R)
print('tax 4 records whose genes lean toward table 3:'); [print('  ',r) for r in G if r['taxonomy_code']=='4' and (r['ATA_Met']>r['ATA_Ile']+r['ATA_Leu'] or r['CTN_Thr']>r['CTN_Leu'])]
