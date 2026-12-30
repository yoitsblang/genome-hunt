import glob,json,gzip
from multiprocessing import Pool
from tiles import job,cut
def go(f):
    o=[]
    for sp,a,un,L,s in job(f):
        c=cut(s); c={k:v for k,v in c.items() if len(v[1])==400 and v[1].count('N')<=4}; o.append((sp,a,un,L,c))
    return o
if __name__=='__main__':
    with Pool(3) as P, gzip.open('tall.jsonl.gz','wt',compresslevel=3) as f:
        n=0
        for r in P.imap(go,sorted(glob.glob('../all/*.fa.gz'))):
            for x in r: f.write(json.dumps(x)+'\n'); n+=1
    print(n)
