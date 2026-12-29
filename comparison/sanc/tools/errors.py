#!/usr/bin/env python3
"""Test of quoted errors: the output of a script of comparison/sanc against a run with another start of the random numbers.
   python3 comparison/sanc/tools/errors.py comparison/sanc/results/prompt.md NEW.md [-v]
Each difference is divided by the two errors in quadrature. Errors from 8 random shifts are right if the rms is about 1 (1.2 for independent
numbers, because the errors themselves are uncertain). Numbers without a printed error are not counted. -v lists the largest."""
import math, re, sys

num=lambda t: float(t.replace('−','-').replace('+','').replace(',',''))
PM=re.compile(r'([−+-]?[\d.]+(?:e[+-]?\d+)?) ?± ?([\d.]+(?:e[+-]?\d+)?)|([−+-]?\d*\.?\d+)\((\d+)\)')
def cell(c):
    m=PM.search(c)
    if not m: return None
    if m[1]: return num(m[1]),float(m[2]),len(m[2].split('.')[1]) if '.' in m[2] and 'e' not in m[2] else 0
    d=len(m[3].split('.')[1]) if '.' in m[3] else 0
    return num(m[3]),int(m[4])*10**-d,d
def tables(p):
    h='';T=[];hd=None
    for l in open(p):
        l=l.strip()
        if l.startswith('#'): h=l.lstrip('# ');hd=None
        elif l.startswith('|'):
            c=[x.strip() for x in l.strip('|').split('|')]
            if re.match(r'^[-: ]+$',c[0]) and len(c)>1 and all(re.match(r'^[-: ]*$',x) for x in c): continue
            if hd is None: hd=c
            else: T.append((h,hd,c))
    return T
def values(t):
    h,hd,c=t; o=[]
    for i,x in enumerate(c):
        v=cell(x)
        if v: o.append((i,)+v)
        elif i and hd[i:i+1] and re.search(r'error$|^±$',hd[i]):
            try: o.append((i-1,num(c[i-1]),num(x),len(x.split('.')[1]) if '.' in x else 0))
            except ValueError: pass
    return o

def main(old, new, verbose):
    stored, pulls = {}, []
    for t in tables(old): stored.setdefault((t[0], t[2][0]), []).append(t)
    for t in tables(new):
        rows = stored.get((t[0], t[2][0]))
        if not rows: continue
        a = rows.pop(0); va = {v[0]: v[1:] for v in values(a)}
        for i, y, g, _ in values(t):
            if i not in va or va[i][:2] == (y, g): continue
            x, e, d = va[i]; r = 0.29 * 10 ** -d  # rounding
            pulls.append(((y - x) / math.sqrt(e * e + g * g + 2 * r * r), t[0], t[2][0], a[1][i], a[2][i], t[2][i]))
    n = len(pulls)
    if not n: sys.exit('no numbers with errors that differ')
    print(f'{n} numbers, rms {math.sqrt(sum(p[0] ** 2 for p in pulls) / n):.2f}, above 3 errors: {sum(abs(p[0]) > 3 for p in pulls)}, above 5: {sum(abs(p[0]) > 5 for p in pulls)}')
    if verbose:
        for p in sorted(pulls, key=lambda p: -abs(p[0]))[:10]: print('%6.1f  %s | %s | %s: %s -> %s' % p)

args = [a for a in sys.argv[1:] if a != '-v']
if len(args) != 2: sys.exit(__doc__)
main(*args, '-v' in sys.argv)
