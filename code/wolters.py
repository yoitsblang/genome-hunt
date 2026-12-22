import zipfile,io,re,csv,sys,collections as C
import xml.etree.ElementTree as E
z=zipfile.ZipFile(sys.argv[1]); print([ (i.filename,i.file_size) for i in z.infolist()][:12])
n=[i for i in z.namelist() if re.search(r'table_1\.xlsx$',i,re.I)][0]; x=zipfile.ZipFile(io.BytesIO(z.read(n))); N={'m':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
ss=[''.join(t.text or '' for t in s.iter('{%s}t'%N['m'])) for s in E.fromstring(x.read('xl/sharedStrings.xml'))] if 'xl/sharedStrings.xml' in x.namelist() else []
def col(r): 
    k=0
    for ch in re.match('[A-Z]+',r).group(): k=k*26+ord(ch)-64
    return k-1
for sh in sorted(i for i in x.namelist() if re.match(r'xl/worksheets/sheet\d+\.xml',i)):
    R=[]
    for r in E.fromstring(x.read(sh)).iter('{%s}row'%N['m']):
        d={}
        for c in r:
            v=c.find('m:v',N); t=c.get('t'); val=(ss[int(v.text)] if t=='s' else v.text) if v is not None else ''.join(q.text or '' for q in c.iter('{%s}t'%N['m'])); d[col(c.get('r'))]=val
        R.append([d.get(k,'') or '' for k in range(max(d)+1 if d else 0)])
    print('==',sh,len(R)); [print('  ',[c[:28] for c in r[:22]]) for r in R[:4]]
    with open(sys.argv[2]+'_'+re.search(r'\d+',sh.split('/')[-1]).group()+'.tsv','w',encoding='utf8',newline='') as o: csv.writer(o,delimiter='\t').writerows(R)
