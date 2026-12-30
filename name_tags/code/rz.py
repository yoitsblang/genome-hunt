import io,urllib.request,zipfile,sys
class R(io.RawIOBase):
    def __init__(s,u): s.u=u; s.p=0; r=urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'research script','Range':'bytes=0-0'}),timeout=60); s.n=int(r.headers['Content-Range'].split('/')[1])
    def seekable(s): return True
    def readable(s): return True
    def seek(s,o,w=0): s.p=o if w==0 else s.p+o if w==1 else s.n+o; return s.p
    def tell(s): return s.p
    def readinto(s,b):
        n=min(len(b),s.n-s.p)
        if n<=0: return 0
        d=urllib.request.urlopen(urllib.request.Request(s.u,headers={'User-Agent':'research script','Range':f'bytes={s.p}-{s.p+n-1}'}),timeout=300).read(); b[:len(d)]=d; s.p+=len(d); return len(d)
def op(k): return zipfile.ZipFile(io.BufferedReader(R(f'https://zenodo.org/api/records/24122066/files/{k}/content'),1<<22))
if __name__=='__main__':
    z=op(sys.argv[1])
    for i in z.infolist():
        if len(sys.argv)<3 or sys.argv[2] in i.filename: print(i.filename,round(i.compress_size/1e6,1),round(i.file_size/1e6,1))
