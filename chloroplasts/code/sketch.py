# streams the plastid reference files -> sk_<n>.npz (sketch of every 5,000-letter window) and names_<n>.json; small memory
import gzip,sys,json,re,numpy as np
n=sys.argv[1]; K=21; W=5000; TH=np.uint64(2**64//128); f=gzip.open(f'DATA/ncbi_plastid/plastid.{n}.genomic.gbff.gz','rt',encoding='latin1',errors='replace',newline='\n')
T=np.full(256,4,np.uint8); 
for i,c in enumerate('acgt'): T[ord(c)]=i; T[ord(c.upper())]=i
def mix(x): x=x.copy(); x^=x>>np.uint64(33); x*=np.uint64(0xff51afd7ed558ccd); x^=x>>np.uint64(33); x*=np.uint64(0xc4ceb9fe1a85ec53); x^=x>>np.uint64(33); return x
def sk(s):
    a=T[np.frombuffer(s,np.uint8)]; b=a.astype(np.uint64); m=len(a)-K+1; F=np.zeros(m,np.uint64); R=np.zeros(m,np.uint64); bad=np.zeros(m,bool)
    for j in range(K): x=b[j:j+m]; F|=(x&np.uint64(3))<<np.uint64(2*(K-1-j)); R|=((np.uint64(3)-(x&np.uint64(3))))<<np.uint64(2*j)
    c=np.concatenate([[0],np.cumsum(a==4)]); bad=(c[K:]-c[:-K])>0; h=mix(np.minimum(F,R)); k=np.where((h<TH)&~bad)[0]   # every 128th word, the same words in every genome
    return (h[k]&np.uint64(2**32-1)).astype(np.uint32),(k//W).astype(np.uint16)
names=[];H=[];G=[];L=[];st=0;seq=[];lin='';org='';acc='';de='';ln=0
for l in f:
    if st==2:
        if l[0]=='/':
            s=''.join(seq).encode(); 
            if len(s)>20000: h,w=sk(s); H.append(h); G.append(w); L.append(len(h)); names.append([acc,org,lin.strip().rstrip('.'),len(s),same]); 
            st=0; seq=[]
            if len(names)%500==0: print(len(names),flush=True)
        else: seq.append(l[10:].replace(' ','').strip())
    elif l.startswith('VERSION'): acc=l.split()[1]; same=''
    elif l.startswith('  ORGANISM'): org=l[12:].strip(); lin=''; st=1
    elif st==1:
        if l.startswith('            '): lin+=' '+l.strip()
        else: st=0
    elif 'identical to' in l or 'derived from' in l: 
        m=re.search(r'(?:identical to|derived from)\s+(\w+)',l); same=m.group(1) if m else ''
    if l.startswith('ORIGIN'): st=2
np.savez(f'sk_{n}.npz',H=np.concatenate(H),W=np.concatenate(G),L=np.array(L,np.int32)); json.dump(names,open(f'names_{n}.json','w')); print('done',len(names),sum(L))
