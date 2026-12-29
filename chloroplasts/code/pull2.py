import gzip,sys,json,re
n=sys.argv[1]; A=set(json.load(open('short_place.json'))['all']); f=gzip.open(f'DATA/ncbi_plastid/plastid.{n}.genomic.gbff.gz','rt',encoding='latin1',errors='replace',newline='\n'); M={}; head=[]; on=None; st=0; seq=[]
for l in f:
    if l.startswith('LOCUS'): head=[l]; st=1; on=None; seq=[]
    elif st==1:
        if l.startswith('VERSION'):
            on=l.split()[1]; st=1 if on in A else 0
        head.append(l)
        if l.startswith('     gene') or len(head)>400: st=2
        if l.startswith('ORIGIN'): st=3
    elif st==2:
        if l.startswith('ORIGIN'): st=3
    elif st==3:
        if l[0]=='/': open(f'gb/{on}.fa','w').write('>'+on+' '+re.sub(r'\s+',' ',''.join(x for x in head if x.startswith('DEFINITION'))[12:]).strip()+'\n'+''.join(seq)+'\n'); M[on]=''.join(head); st=0
        else: seq.append(l[10:].replace(' ','').strip().upper())
json.dump(M,open(f'headsp_{n}.json','w')); print(n,len(M))
