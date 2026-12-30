import sys; sys.path.insert(0,'TOOLS/lib')
import zstandard,io,statistics as st
def rd(f):
    with open(f,'rb') as h:
        t=io.TextIOWrapper(zstandard.ZstdDecompressor().stream_reader(h,read_across_frames=True),encoding='ascii'); n=None; s=[]
        for l in t:
            if l[0]=='>':
                if n is not None: yield n,''.join(s)
                n=l[1:].strip(); s=[]
            else: s.append(l.strip())
        if n is not None: yield n,''.join(s)
if __name__=='__main__':
    L=[(n,len(s)) for n,s in rd(sys.argv[1])]; z=sorted((x for _,x in L),reverse=True); t=sum(z); c=0
    for x in z:
        c+=x
        if c>=t/2: break
    print(sys.argv[1],len(L),t,'N50',x,'max',z[:5],'>=1000:',sum(a>=1000 for a in z),L[0])
