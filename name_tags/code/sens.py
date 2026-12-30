import re,json,collections
x=open('ref/sangster.xml',encoding='utf8').read(); s=re.sub(r'\s+',' ',re.sub(r'<[^>]+>',' ',x)); s=s[s.index('Hydrobates castro')-9000:]
K={r['acc'].split('.')[0]:r for r in json.load(open('ref/k2.json'))}; R={r['acc'].split('.')[0]:r for r in json.load(open('ref/ref.json'))}; B=json.load(open('ref/bc.json'))
c=collections.Counter()
for m in re.finditer(r'([A-Z][a-z]+ [a-z ]+?)\s*,\s*([A-Z]{2}\d{6})\s*\(\s*(NC_\d+)\s*\)\s*,\s*([^;:]{3,80})',s):
    sp,a,nc,why=m.groups(); why=why.strip()
    if nc not in R: c['gone from RefSeq '+why[:18]]+=1; continue
    kind='mis' if re.match(r'misid|mislab',why) else ('chimera' if 'chimera' in why else 'other'); f=nc in K; c[(kind,'flagged' if f else 'not')]+=1
    if kind!='other' and not f:
        q=R[nc]['acc']; o=B['OWN'].get(q,[]); h=B['HIT'].get(q,[]); print(kind,nc,sp,'now called',R[nc]['org'],'own n',B['nown'].get(q,0),'best own',o[0][0] if o else None,'top',[(t[0],t[3][:24]) for t in h[:2]])
print(c)
