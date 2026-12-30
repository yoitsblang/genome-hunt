def rel(x,y):
    a,b=str(x),str(y)
    if a[:-1]==b: return 'lost last digit'
    if b[:-1]==a: return 'extra digit at the end'
    if a[1:]==b: return 'lost first digit'
    if b[1:]==a: return 'extra first digit'
    if len(a)==len(b):
        d=[i for i in range(len(a)) if a[i]!=b[i]]
        if len(d)==1: return 'one digit wrong'
        if len(d)==2 and d[1]==d[0]+1 and a[d[0]]==b[d[1]] and a[d[1]]==b[d[0]]: return 'two digits swapped'
        if len(d)==2 and a[d[0]]==b[d[1]] and a[d[1]]==b[d[0]]: return 'two digits swapped (apart)'
    if len(a)==len(b)+1 and any(a[:i]+a[i+1:]==b for i in range(len(a))): return 'a digit lost inside'
    if len(b)==len(a)+1 and any(b[:i]+b[i+1:]==a for i in range(len(b))): return 'a digit added inside'
