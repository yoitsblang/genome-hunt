import re,urllib.request,json,time
A='GCA_902459835.1 GCA_990208332.1 GCA_990208390.1 GCA_977968035.1 GCA_977968465.1 GCA_977968725.1 GCA_977966535.1 GCA_977966525.1 GCA_977968625.1 GCA_977969515.1 GCA_977968595.1 GCA_982553065.1'.split()
o={}
for a in A:
    x=urllib.request.urlopen(urllib.request.Request('https://www.ebi.ac.uk/ena/browser/api/xml/'+a,headers={'User-Agent':'research script'}),timeout=60).read().decode()
    m=re.search(r'wgs/public/\w+/(\w+)01\.fasta',x); o[a]=m and m.group(1); time.sleep(.4)
json.dump(o,open('pre.json','w')); print(o)
