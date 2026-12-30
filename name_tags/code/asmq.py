# short version: the first 250 million letters of a genome against word samples of chosen runs
import sys,numpy as np,time
from idr import kmers,pick
from asmid import blocks,canon
name,pre=sys.argv[1:3]; R=[(r,)+(lambda z:(z['k'],str(z['sp'])))(np.load(f'rk/{r}.npz')) for r in sys.argv[3:]]
u=f'https://ftp.ebi.ac.uk/pub/databases/ena/wgs/public/{pre[:3].lower()}/{pre}01.fasta.gz'; tot=0; nk=0; m=np.zeros(len(R)); buf=b''
for y in blocks(u,75):
    buf+=y; c=buf.rfind(b'\n')+1; S=b''.join(b'N' if l[:1]==b'>' else l for l in buf[:c].split(b'\n')); buf=buf[c:]; tot+=len(S)
    a,ok=kmers(S)
    if not len(a): continue
    c=canon(a[ok]); c=np.unique(c[pick(c)]); nk+=len(c)
    for q,(r,rk,sp) in enumerate(R): z=np.searchsorted(rk,c); z[z==len(rk)]=0; m[q]+=(rk[z]==c).sum()
print(name,pre,'%.0f M letters'%(tot/1e6),{f'{r} {sp}':round(1000*v/nk,2) for (r,_,sp),v in zip(R,m)},flush=True)
