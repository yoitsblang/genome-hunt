"""Two independent tests per genome x codon: (1) all-life blind profile, (2) relatives, using only OTHER codons."""
import pickle,re,numpy as np,collections as C
AA='ARNDCQEGHILKMFPSTWYV'; NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]
G,F=pickle.load(open('work/data/mito_codons.pkl','rb'))
for g in G: g['tax']=g['tax']+['?']*max(0,6-len(g['tax']))
res={}
for x in 'ABC': res.update(pickle.load(open(f'work/data/mito_aln_{x}.pkl','rb')))
txt=open('work/data/ncbi_mito/gc.prt').read()
TT={int(m[1]):m[2] for m in re.finditer(r'\bid (\d+)\s*,\s*ncbieaa\s+"([^"]+)"',txt)}
BG=np.array([.07,.03,.04,.03,.012,.025,.03,.065,.025,.085,.15,.03,.05,.08,.045,.085,.06,.022,.04,.065]); BG/=BG.sum()
n=len(G); eps=.03
T=np.array([[AA.find(x) if x!='*' else 20 for x in TT.get(g['tt'],TT[1])]+[20] for g in G])
def clade(g):
    t=g['tax']; return ' > '.join(t[1:5] if t[1]=='Metazoa' or t[1]=='Fungi' else t[1:4])
cl=[clade(g) for g in G]; cn=C.Counter(cl); names=sorted(k for k,v in cn.items() if v>=8); cid={k:i for i,k in enumerate(names)}
ci=np.array([cid.get(c,-1) for c in cl]); fam=[(cl[i],g['tax'][-1]) for i,g in enumerate(G)]; fn=C.Counter(fam); w=np.array([1/fn[x] for x in fam])
S1=np.zeros((n*65,20)); S2=np.zeros((n*65,20)); N=np.zeros(n*65)
for f,r in res.items():
    ok=(r['cols']>=0)&np.repeat(r['sc']>60,np.diff(r['off'])); ok[r['off'][:-1]]=False
    gi=r['gi'][ok]; col=r['cols'][ok]; cd=np.minimum(r['cod'][ok],64).astype(int); L=len(r['p']); key=gi*65+cd
    l1=np.log((1-eps)*r['p']/BG+eps); 
    for a in range(20): S1[:,a]+=np.bincount(key,l1[col,a],n*65)
    N+=np.bincount(key,minlength=n*65)
    for c in range(len(names)):
        m=ci[gi]==c; g2,c2,d2=gi[m],col[m],cd[m]; aa=T[g2,d2]
        full=np.zeros((L,65,21)); np.add.at(full,(c2,d2,aa),w[g2]); tot=full.sum(1)
        for x in range(64):
            mm=d2==x
            if not mm.any(): continue
            cnt=(tot-full[:,x])[:,:20]; p=(cnt+1.0*r['p'])/(cnt.sum(1,keepdims=True)+1.0)
            S2[g2[mm]*65+x] += 0  # keep shape
            np.add.at(S2,g2[mm]*65+x,np.log((1-eps)*p[c2[mm]]/BG+eps))
S1=S1.reshape(n,65,20)[:,:64]; S2=S2.reshape(n,65,20)[:,:64]; N=N.reshape(n,65)[:,:64]
np.savez('work/data/mito_scores2.npz',S1=S1,S2=S2,N=N,ci=ci)
def call(S):
    o=np.argsort(-S,2); return o[:,:,0],np.take_along_axis(S,o[:,:,:1],2)[...,0]-np.take_along_axis(S,o[:,:,1:2],2)[...,0]
b1,m1=call(S1); b2,m2=call(S2); E=T[:,:64]; hc=(ci>=0)[:,None]
conf=(m1>8)&(N>=4)&(~hc|((m2>8)&(b1==b2)))
print('confident',conf.sum(),'agree with listed code',round((conf&(b1==E)).sum()/conf.sum(),5))
D=C.defaultdict(list)
for i,j in zip(*np.nonzero(conf&(b1!=E))):
    if G[i]['tax'][2]=='Streptophyta': continue
    D[(COD[j],('*' if E[i,j]==20 else AA[E[i,j]])+'>'+AA[b1[i,j]],' > '.join(G[i]['tax'][1:5]))].append((min(m1[i,j],m2[i,j] if ci[i]>=0 else 1e9),i,j))
pickle.dump(dict(D),open('work/data/mito_dis2.pkl','wb'))
print('disagreements (no land plants)',sum(map(len,D.values())),'in',len(D),'groups')
for k,v in sorted(D.items(),key=lambda x:-max(x[1])[0])[:95]:
    m,i,j=max(v); print(k,'n=%d/%d'%(len(v),sum(' > '.join(g['tax'][1:5])==k[2] for g in G)),'t%d'%G[i]['tt'],G[i]['org'],G[i]['acc'],'m %.0f/%s sites %d'%(m1[i,j],'%.0f'%m2[i,j] if ci[i]>=0 else '-',N[i,j]))
