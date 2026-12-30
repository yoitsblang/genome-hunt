import sys,urllib.request,numpy as np
sys.path.insert(0,'TOOLS/lib'); import zstandard
r=sys.argv[1]; mn=int(sys.argv[2]); out=sys.argv[3]
q=urllib.request.urlopen(f'https://s3.amazonaws.com/logan-pub/c/{r}/{r}.contigs.fa.zst',timeout=120)
rd=zstandard.ZstdDecompressor().stream_reader(q,read_across_frames=True); rest=b''; h=None; seq=[]; n=0; kept=0; tot=0
o=open(out,'w',newline='\n')
def put():
    global kept,tot
    if h is None: return
    s=b''.join(seq)
    if len(s)>=mn: o.write('>'+h+'\n'+s.decode()+'\n'); kept+=1; tot+=len(s)
while 1:
    b=rd.read(1<<22)
    if not b: break
    L=(rest+b).split(b'\n'); rest=L.pop()
    for l in L:
        if l[:1]==b'>': put(); h=l[1:].decode().strip(); seq=[]; n+=1
        else: seq.append(l.strip())
if rest: seq.append(rest.strip())
put(); o.close(); print(r,'contigs',n,'kept',kept,round(tot/1e6,2),'Mb')
