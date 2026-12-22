"""Annotation-free codon test on any FASTA. usage: rawtest.py out.pkl name=fasta[:minlen:maxgc] ...
For all 64 codons: strongly conserved profile columns (>60% one amino acid) hit by that codon, and log-odds per amino acid.
The profiles come from other species; the alignment scores AAG,AAA,ATA,TGA,AGA,AGG,CTG,TAA,TAG as neutral, so those codons cannot steer it."""
import re,sys,gzip,pickle,collections as C
A=sys.argv[1:]; dst=A[0]; pre=open('work/tools/relatives.py').read().split("seqs={};")[0]; sys.argv=['x']; exec(pre.replace('@njit(cache=True)','@njit'))
Tt=str.maketrans('ACGTN','TGCAN'); lut={c:i for i,c in enumerate(COD)}; tr=np.array([AA.find(x) if x!='*' else 20 for x in STD]+[20])
for c in('TGA','ATA','AGA','AGG','AAA','AAG','CTG','TAA','TAG'): tr[COD.index(c)]=20
GEN=('cox1','cox2','cox3','cob','nad1','nad4','nad5','atp6','atp9','nad3','nad2'); OUT={}
def fasta(p,mn,mg):
    S={};n=None
    for l in (gzip.open(p,'rt') if p.endswith('gz') else open(p)):
        if l[0]=='>': n=l[1:].split()[0]; S[n]=[]
        else: S[n].append(l.strip().upper())
    for n,s in S.items():
        s=''.join(s); a=len(s)-s.count('N')
        if len(s)>=mn and (s.count('G')+s.count('C'))/max(a,1)<mg: yield n,s
for a in A[1:]:
    nm,p=a.split('=',1); q=p.split('|'); mn=int(q[1]) if len(q)>1 else 900; mg=float(q[2]) if len(q)>2 else .31
    H=C.defaultdict(list); tot=0
    for n,s in fasta(q[0],mn,mg):
        tot+=len(s)
        for st,x in((1,s),(-1,s.translate(Tt)[::-1])):
            for fr in range(3):
                cd=np.array([lut.get(x[k:k+3],64) for k in range(fr,len(x)-2,3)]); qq=tr[cd]
                for f in GEN:
                    pr=res[f]['p']; S=np.zeros((len(pr),21),np.float32); S[:,:20]=2*np.log2(pr/BG); S[:,20]=-1
                    for k in range(0,len(qq),1100):
                        b,ou=local(S,qq[k:k+1500],12.,1.)
                        if b>=70: H[f].append((float(b),n,st,fr,k,ou.copy(),cd[k:k+1500],x))
    mp={}
    for f,h in H.items():
        for b,n,st,fr,k,ou,cd,x in sorted(h,key=lambda z:-z[0]):
            for i in np.nonzero(ou>=0)[0]:
                if cd[i]<64: mp.setdefault((f,int(ou[i])),(COD[cd[i]],n,st,fr+3*(k+int(i)),round(b)))
    OUT[nm]=mp; cnt={c:C.Counter() for c in COD}; L=C.defaultdict(lambda:np.zeros(20)); N=C.Counter()
    for (f,j),v in mp.items():
        pr=res[f]['p'][j]; c=v[0]; N[c]+=1; L[c]+=np.log((1-.03)*pr/BG+.03)
        if pr.max()>.6: cnt[c][AA[pr.argmax()]]+=1
    print('##',nm,'bp',tot,'genes',{f:len({j for g,j in mp if g==f}) for f in H},flush=True)
    for c in('AAG','AAA','ATG','ATA','CTG','TTG','TGA','TGG','AGA','AGG','CGA','CGG','TAA','TAG','CTA','CTT','CTC','ACG','GCG','TCG'):
        if N[c]==0: continue
        o=np.argsort(-L[c]); exp=STD[COD.index(c)]
        print('  ',c,exp,'n',N[c],'strong',dict(cnt[c].most_common(4)),'best',AA[o[0]],round(L[c][o[0]]-L[c][o[1]],1),'over',AA[o[1]], ('| vs listed %.1f'%(L[c][o[0]]-L[c][AA.index(exp)]) if exp!='*' and AA[o[0]]!=exp else ''),flush=True)
pickle.dump(OUT,open(dst,'wb'))
