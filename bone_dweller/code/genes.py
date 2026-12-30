# all bacterial / mitochondrial protein matches along a genome: python genes.py acc [acc ...]
import sys,json,glob; A=sys.argv[1:]
import numpy as np
from numba import njit
import bx
from bx import *
@njit(cache=True)
def allh(q,D,off,P,k,S,minS,out,mx):
    last={0:0}; last.clear(); L=len(q); n=0
    for i in range(L-k+1):
        w=0; ok=True
        for j in range(k):
            c=q[i+j]
            if c>19: ok=False; break
            w=w*20+c
        if not ok: continue
        for z in range(off[w],off[w+1]):
            d=P[z]; dg=d-i
            if dg in last and last[dg]>i: continue
            sc=0
            for j in range(k): sc+=S[q[i+j],D[d+j]]
            b=sc; a=i+k; e=d+k; m=sc; re_=a
            while a<L and e<len(D) and D[e]<20:
                m+=S[q[a],D[e]]; a+=1; e+=1
                if m>b: b=m; re_=a
                if m<b-20: break
            a=i-1; e=d-1; m=b; rs=i
            while a>=0 and e>=0 and D[e]<20:
                m+=S[q[a],D[e]]
                if m>b: b=m; rs=a
                a-=1; e-=1
                if m<b-20: break
            if b>45: last[dg]=re_
            if b>=minS and n<mx: out[n,0]=b; out[n,1]=rs; out[n,2]=re_; out[n,3]=d-i+rs; n+=1
    return n
def seqs(A):
    r={}
    for f in sorted(glob.glob('all/*.fa.gz')):
        t=gzip.open(f,'rt',encoding='utf8').read()
        for a in A:
            i=t.find('>'+a+' ')
            if i>=0: j=t.find('>',i+1); b=t[i:j if j>0 else None].split('\n'); r[a]=(b[0][1:],''.join(b[1:]).upper())
        if len(r)==len(A): break
    return r
if __name__=='__main__':
    Z=seqs(A); z=np.load('bxdb.npz'); D=z['D']; st=z['st']; kd=z['kind']; N=json.load(open('bxnames.json')); off,P=index(D,5); bit=lambda s:(0.318*s+2.01)/0.6931; buf=np.zeros((400000,4),np.int64)
    for a in A:
        h,s=Z[a]; L=len(s); H=[]
        for f in range(6):
            t=(s if f<3 else rc(s))[f%3:]; q=tr(t); n=allh(q,D,off,P,5,S,110,buf,400000)
            for x in buf[:n]:
                j=int(np.searchsorted(st,x[3],side='right')-1); qs,qe=int(x[1])*3+f%3,int(x[2])*3+f%3
                if f>2: qs,qe=L-qe,L-qs
                idt=float((q[x[1]:x[2]]==D[x[3]:x[3]+x[2]-x[1]]).mean()); H.append((float(bit(x[0])),qs,qe,'+' if f<3 else '-',idt,N[j],int(kd[j])))
        H.sort(reverse=True); K=[]
        for x in H:
            if all(min(x[2],k[2])-max(x[1],k[1])<0.5*(x[2]-x[1]) for k in K): K.append(x)
        print('=====',a,h[len(a)+1:][:90],L)
        for x in sorted(K,key=lambda x:x[1]): print(f"  {x[1]:6d}-{x[2]:6d} {x[3]} {x[0]:5.0f} bits {(x[2]-x[1])//3:4d}aa {x[4]:.0%} {'MITO ' if x[6] else 'BACT '}{x[5][:105]}")
