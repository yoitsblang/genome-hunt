# rule 6, counting distinct places in the genome (not pieces)
import mk,re,sys,json,numpy as np,os,urllib.request
from seed import fa
def search_loci(Q,C,minsc=40):
    QE=[mk.enc(s) for _,s in Q]; H={}
    k=5
    for qi,q in enumerate(QE):
        for i in range(len(q)-k+1):
            w=q[i:i+k]
            if (w==20).any(): continue
            key=int(w[0])*160000+int(w[1])*8000+int(w[2])*400+int(w[3])*20+int(w[4])
            H.setdefault(key,[]).append((qi,i))
    loci={}
    for cid,(cn,cs) in enumerate(C):
        for fi,fr in enumerate(mk.frames(cs)):
            if len(fr)<k: continue
            g=fr.astype(np.int64); key=(g[:-4]*160000+g[1:-3]*8000+g[2:-2]*400+g[3:-1]*20+g[4:])
            bad=np.zeros(len(key),bool)
            for d in range(k): bad|=fr[d:len(fr)-k+1+d]==20
            for ti in np.nonzero(~bad)[0]:
                hs=H.get(int(key[ti]))
                if not hs: continue
                for qi,q0 in hs:
                    sc,lo,hi,mm=mk.ext(QE[qi],fr,q0,ti,mk.P)
                    if sc>=minsc:
                        st=(ti-q0)*3                       # rough start on the piece
                        key2=(qi,cid,fi%3 if fi<3 else 3+fi%3,st//2000)
                        a=loci.get(key2)
                        if a is None or sc>a[0]: loci[key2]=(sc,hi-lo,mm,len(QE[qi]))
    return loci
def count(C,nm,Q):
    L=search_loci(Q,C); mb=sum(len(s) for _,s in C)/1e6
    good=[(k,v) for k,v in L.items() if v[1]/v[3]>=0.5 and v[2]/max(v[1],1)>=0.4]
    # one place can be hit by several queries: keep distinct (piece, frame, block)
    places={(k[1],k[2],k[3]) for k,_ in good}
    print(f'{nm[:40]:40s} {mb:6.2f} Mb  places {len(places):4d}  = {len(places)/mb:5.2f} per Mb',flush=True)
    return nm,round(mb,2),len(places),round(len(places)/mb,2)
if __name__=='__main__':
    pat=re.compile(r'collagenase|S8 family|U32 family|M9 family|M4 family|collagen-like',re.I)
    Q=[]; seen=set()
    for n,s in mk.prots('SR.faa.gz'):
        if pat.search(n) and len(s)>=150:
            if s[:40] in seen: continue
            seen.add(s[:40]); Q.append((re.sub(r'\s*\[.*','',n.split(' ',1)[1])[:38],s))
    print('query proteins',len(Q),flush=True)
    out=[count([(n,s) for n,s in fa('dom.fa')],'BONE ORGANISM (from horse bone)',Q)]
    for acc,nm in [('GCF_000024865.1','Streptosporangium roseum'),('GCF_014203715.1','Streptosporangium saharense'),('GCF_039537505.1','Streptosporangium oxazolinicum'),('GCF_051390675.1','Streptosporangium heterodermiicola'),('GCF_008728085.1','Microbispora cellulosiformans'),('GCF_040614315.1','Streptosporangium sp. NPDC006007')]:
        out.append(count([(n.split()[0],s) for n,s in fa(f'g_{acc}.fna.gz')],nm,Q))
    json.dump(out,open('genes2.json','w'))
