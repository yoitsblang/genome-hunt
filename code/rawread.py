"""Reads centroided spectra from Thermo .raw files (format version 66) without any vendor software.
Layout worked out from the file itself and public format notes. load(path) -> arrays of MS2 spectra."""
import struct,mmap,sys,numpy as np
SZ={0:0,1:1,2:1,3:1,4:1,5:1,6:2,7:2,8:4,9:4,10:4,11:8}; FM={6: '<h', 7: '<H', 8: '<i', 9: '<I', 10: '<f', 11: '<d', 5: 'u1', 1: 'i1'}
def _hdr(b,o): return struct.unpack('<8I2f',b[o:o+40])
def _size(h): return 40+4*(h[1]+h[2]+h[4]+h[5]+h[6]+h[7])
def _first(b,n):
    a=np.frombuffer(b[:min(n,40_000_000)],np.uint8); best=None
    for al in range(4):
        v=a[al:al+4*((len(a)-al)//4)].view('<u4'); f=v.view('<f4')
        with np.errstate(all='ignore'): c=np.nonzero((f[8:-1]>=40)&(f[8:-1]<2500)&(f[9:]>f[8:-1]+10)&(f[9:]<=6000)&(v[:-9]<=4)&(v[2:-7]>0)&(v[2:-7]<2000000)&(v[1:-8]<8000000))[0]
        for i in c:
            o=al+4*int(i); h=_hdr(b,o); k=0; q=o
            while k<4:
                h=_hdr(b,q)
                if not(h[0]<=4 and 0<h[2]<2000000 and 40<=h[8]<h[9]<=6000): break
                q+=_size(h); k+=1
                if q+40>n: break
            if k==4: best=o if best is None else min(best,o); break
    return best
def meta(b,n):
    p0=_first(b,n); 
    if p0 is None: raise ValueError('no spectra found')
    # address table: ..., index, data(=p0), instlog, errorlog, 0, events, params
    pat=struct.pack('<Q',p0); i=b.find(pat,p0+1000)
    while i>=0:
        A=struct.unpack('<8Q',b[i-8:i+56])
        if all(p0<x<n for x in(A[0],A[5],A[6])) and A[0]<A[6]: 
            e=struct.unpack('<5I',b[A[0]:A[0]+20]); e2=struct.unpack('<5I',b[A[0]+88:A[0]+108])
            if e2[1]==e[1]+1: break
        i=b.find(pat,i+1)
    if i<0: raise ValueError('no address table')
    idx,_,_,_,_,ev,par=A[:7]; N=0
    while struct.unpack('<I',b[idx+88*N+4:idx+88*N+8])[0]==N and idx+88*N<ev: N+=1
    lab='Monoisotopic M/Z:'.encode('utf-16le'); q=b.find(lab,p0); H=None
    while q>=0 and H is None:
        for s in range(q,q-20000,-1):
            c=struct.unpack('<I',b[s:s+4])[0]
            if not 3<c<400: continue
            o=s+4; F=[]
            try:
                for _ in range(c):
                    t,l,k=struct.unpack('<3I',b[o:o+12])
                    if t>13 or k>120 or l>5000: raise ValueError
                    F.append((t,l,b[o+12:o+12+2*k].decode('utf-16le'))); o+=12+2*k
            except Exception: continue
            if any('Monoisotopic' in x[2] for x in F): H=F; break
        if H is None: q=b.find(lab,q+10)
    off={}; o=0
    for t,l,nm in H: off[nm.strip().rstrip(':')]=(o,t); o+=l if t==12 else 2*l if t==13 else SZ[t]
    return p0,idx,N,par,off,o
def load(path,K=150,per=8,verbose=True):
    f=open(path,'rb'); b=mmap.mmap(f.fileno(),0,access=mmap.ACCESS_READ); n=len(b); p0,idx,N,par,off,rs=meta(b,n)
    I=np.frombuffer(b[idx:idx+88*N],np.uint8).reshape(N,88); rel=I[:,72:80].copy().view('<u8')[:,0]; rt=I[:,24:32].copy().view('<f8')[:,0]
    P=np.frombuffer(b[par:par+rs*N],np.uint8).reshape(N,rs)
    def col(nm):
        o,t=off[nm]; return P[:,o:o+SZ[t]].copy().view(FM[t])[:,0]
    z=col('Charge State'); mono=col('Monoisotopic M/Z'); wid=col('MS2 Isolation Width'); ms2=wid>0; sel=np.nonzero(ms2&(mono>100)&(z>=2)&(z<=6))[0]
    if verbose: print(path.split('/')[-1],'scans',N,'last RT %.1f min'%rt[-1],'fragment scans',int(ms2.sum()),'usable',len(sel),flush=True)
    m=len(sel); MZ=np.zeros((m,K),np.float32); IN=np.zeros((m,K),np.float32); cnt=np.zeros(m,np.int32)
    for r,s in enumerate(sel):
        o=p0+int(rel[s]); h=_hdr(b,o); q=o+40+4*h[1]; k=struct.unpack('<I',b[q:q+4])[0]
        if k==0 or 8*k+4>4*h[2]+8: continue
        a=np.frombuffer(b[q+4:q+4+8*k],'<f4').reshape(-1,2); d=np.argsort(-a[:,1],kind='stable'); w=(a[d,0]//100).astype(int); c={}; keep=[]
        for i,g in zip(d,w):
            if c.get(g,0)<per: c[g]=c.get(g,0)+1; keep.append(i)
            if len(keep)==K: break
        keep=np.sort(keep); MZ[r,:len(keep)]=a[keep,0]; IN[r,:len(keep)]=np.sqrt(np.maximum(a[keep,1],0)); cnt[r]=len(keep)
    return dict(scan=sel+1,rt=rt[sel],pm=mono[sel].astype(float),ch=z[sel].astype(np.int32),cnt=cnt,MZ=MZ,IN=IN,_all=(b,p0,rel,mono,ms2,rt))
if __name__=='__main__':
    D=load(sys.argv[1]); b,p0,rel,mono,ms2,rt=D['_all']; ok=tot=0; e=[]
    for s in D['scan'][::max(1,len(D['scan'])//400)]:
        k=s-2
        while k>=0 and ms2[k]: k-=1
        o=p0+int(rel[k]); h=_hdr(b,o); q=o+40+4*h[1]; c=struct.unpack('<I',b[q:q+4])[0]; a=np.frombuffer(b[q+4:q+4+8*c],'<f4').reshape(-1,2); d=(a[:,0]-mono[s-1])/mono[s-1]*1e6; j=np.abs(d).argmin(); tot+=1; ok+=abs(d[j])<10; e.append(d[j])
    print('precursor mass found in the preceding full scan within 10 ppm:',ok,'of',tot,'median error %.2f ppm'%np.median(e)); print('charges',dict(zip(*np.unique(D['ch'],return_counts=True))),'median peaks',np.median(D['cnt']))
