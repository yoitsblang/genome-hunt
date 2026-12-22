"""Which RefSeq mitochondrial records list a genetic code that their own genes contradict? Score every NCBI table by the blind per-codon evidence."""
import pickle,re,numpy as np,collections as C
G,F=pickle.load(open('work/data/mito_codons.pkl','rb')); AA='ARNDCQEGHILKMFPSTWYV'; NC='TCAG'; COD=[a+b+c for a in NC for b in NC for c in NC]
res={}
for x in 'ABC': res.update(pickle.load(open(f'work/data/mito_aln_{x}.pkl','rb')))
txt=open('work/data/ncbi_mito/gc.prt').read(); TT={int(m[1]):m[2] for m in re.finditer(r'\bid (\d+)\s*,\s*ncbieaa\s+"([^"]+)"',txt)}
print('tables',sorted(TT)); print('AAG in every table:',C.Counter(t[COD.index('AAG')] for t in TT.values()),'| CTG:',C.Counter(t[COD.index('CTG')] for t in TT.values()))
BG=np.array([.07,.03,.04,.03,.012,.025,.03,.065,.025,.085,.15,.03,.05,.08,.045,.085,.06,.022,.04,.065]); BG/=BG.sum(); n=len(G)
S=np.zeros((n,65,21)); K=C.defaultdict(C.Counter); GN=C.defaultdict(set)
for f,r in res.items():
    if f in('nad6','nad4l','atp8'): continue
    ok=(r['cols']>=0)&np.repeat(r['sc']>60,np.diff(r['off'])); ok[r['off'][:-1]]=False; ok[r['off'][1:]-1]=False
    gi=r['gi'][ok]; c=np.minimum(r['cod'][ok],64).astype(int); j=r['cols'][ok]; l=np.log(.97*r['p']/BG+.03); np.add.at(S[:,:,:20],(gi,c),l[j]); np.add.at(S[:,:,20],(gi,c),np.log(.03))
    st=r['p'].max(1)[j]>.6; am=r['p'].argmax(1)
    for g,x,y in zip(gi[st],c[st],j[st]): K[(int(g),int(x))][AA[am[y]]]+=1
    for g in set(gi.tolist()): GN[g].add(f)
ids=sorted(TT); M=np.array([[20 if a=='*' else AA.index(a) for a in TT[t]] for t in ids]); L=np.stack([S[:,np.arange(64),m].sum(1) for m in M],1)
out=[]
for i,g in enumerate(G):
    if 'Embryophyta' in g['tax'] or 'Streptophyta' in g['tax'] or g['tt'] not in TT or len(GN[i])<3: continue
    b=int(L[i].argmax()); d=L[i,b]-L[i,ids.index(g['tt'])]
    if d>12: 
        dif=[COD[c]+':'+TT[g['tt']][c]+'>'+TT[ids[b]][c]+str(dict(K[(i,c)].most_common(2))) for c in range(64) if TT[g['tt']][c]!=TT[ids[b]][c] and S[i,c].any()]
        rel=C.Counter(h['tt'] for h in G if h['tax'][-1]==g['tax'][-1] and h is not g); rel=rel or C.Counter(h['tt'] for h in G if h['tax'][-2:-1]==g['tax'][-2:-1] and h is not g)
        out.append((round(float(d),1),g['acc'],g['org'],g['tt'],ids[b],' > '.join(g['tax'][1:2]+g['tax'][-2:]),dict(rel.most_common(3)),dif))
out.sort(key=lambda x:-x[0]); pickle.dump(out,open('work/data/wrong_tables.pkl','wb')); print('records contradicting their listed table:',len(out)); print(C.Counter((o[3],o[4]) for o in out).most_common(30))
for o in out[:75]: print(*o[:5],'|',o[5],'| relatives list',o[6],'|',o[7][:5])
