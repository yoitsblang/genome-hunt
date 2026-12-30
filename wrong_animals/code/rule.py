def wrong(d,ar,asp,br,bsp):
    # d: distance to other family; ar/asp: own relatives / own species; br/bsp: same for the other record (999 = none)
    if d>8 or ar<40 or 9<=asp<40: return False
    if br<40: return True
    if br<=ar-15: return True
    if 40<=asp<999 and not 40<=bsp<999: return True
    return False
def decide(d,ar,asp,br,bsp):
    a=wrong(d,ar,asp,br,bsp); b=wrong(d,br,bsp,ar,asp); return 'undecided' if a==b else ('wrong' if a else 'other')
