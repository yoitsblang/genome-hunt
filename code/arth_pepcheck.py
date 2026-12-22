"""Is an empty protein result real? Counts the mitochondrial peptides the search could have found, and plants the known ones to see if the list holds them."""
import sys,re
src=open('F:/GenomeHunt/tools/arth_pep.py',encoding='utf8').read().split("def forms(p):")[0]; sys.argv=['x',sys.argv[1],sys.argv[2],'x','0.02']; exec(src)
m=[p for p,l in pep.items() if 'nuclear' not in l]; a=[p for p in m if any(x[0][0]=='AGG' for x in info[p])]
print('mitochondrial peptides in the list',len(m),'| of them carrying an AGG reading',len(a),'| neutral',len(m)-len(a),'| share of whole list %.4f%%'%(100*len(m)/len(pep)))
k=[p for p in a if any(x[0]==('AGG','K') for x in info[p])]; r=[p for p in k if len({x[0][1] for x in info[p]})==1]; print('peptides that exist only if AGG is Lys',len(r)); print(sorted(r,key=len)[:12])
s=[p for p in a if {x[0][1] for x in info[p] if x[0][0]=='AGG'}=={'S'}]; print('only if Ser',len(s),sorted(s,key=len)[:6])
