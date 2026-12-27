"""Evaluate a printed LaTeX formula (from body/ID.txt) with mpmath: parse(tex) -> AST, ev(ast, env). Implicit multiplication."""
import re
try:
    from mpmath import mp, mpf, sin, cos, tan, cot, csc, sec, log, exp, sqrt, gamma, pi, ellipk, ellipe, ellippi, hyp2f1, appellf1, legendre, sinh, cosh, tanh, asin, acos, atan
    FN={'sin':sin,'cos':cos,'tan':tan,'cot':cot,'csc':csc,'sec':sec,'log':log,'ln':log,'exp':exp,'sinh':sinh,'cosh':cosh,'tanh':tanh,'Gamma':gamma,'arcsin':asin,'arccos':acos,'arctan':atan}
except ImportError:                       # parsing needs no mpmath
    FN=dict.fromkeys('sin cos tan cot csc sec log ln exp sinh cosh tanh Gamma arcsin arccos arctan'.split())
for _f in ('arcsinh', 'arctanh'): FN.setdefault(_f)          # extract.py writes them with log
def clean(t):
    t=t.replace('\\left.','').replace('\\right.','')
    t=re.sub(r'\\(left|right|bigg|Bigg|big|Big|h|nonumber|displaystyle|textstyle)(?![a-zA-Z])','',t)
    t=re.sub(r'\\(tilde|hat)\{\\(\w+)\}',r' \\\2T ',t); t=re.sub(r'\\tilde\s*\\(\w+)',r' \\\1T ',t)
    t=re.sub(r'\\mathcal\{(\w)\}|\{\\cal (\w)\}',lambda m:' \\cal'+(m[1] or m[2])+' ',t)
    t=re.sub(r'\\mathbf\{([KE])\}|\{\\bf ([KE])\}',lambda m:' \\ell'+(m[1] or m[2])+' ',t)
    t=re.sub(r'\\mbox\{(arcsinh|arctanh)\}',r' \\\1 ',t); t=re.sub(r'\\mathbf\{\\Pi\}',r' \\Pi ',t)
    t=re.sub(r'F_D\^\{\(\d\)\}',r'\\FD ',t); t=re.sub(r',\s*;',';',t)
    t=re.sub(r'\{\}_2 ?F_1','\\\\hyp ',t); t=t.replace('\\times','*').replace('\\cdot','*').replace('\\vert','|').replace('\\Big|','|')
    t=re.sub(r'([A-Za-z])\^2_0',r'\1_0^2',t)
    t=re.sub(r'\\label\{[^}]*\}','',t); t=re.sub(r'\\\\|&|\\[ ,;!]|~|\\\s','  ',t); return t
TOK=re.compile(r'\s*(\\[a-zA-Z]+|\\[{}|]|\d+(?:\.\d+)?|[A-Za-z]|[()\[\]{}^_+\-*/=,;|])')
def lex(t):
    t=clean(t).strip().rstrip('., \n'); i=0; o=[]
    while i<len(t):
        m=TOK.match(t,i)
        if not m:
            if t[i:].strip()=='' : break
            if t[i] in ".'": i+=1; continue
            raise SyntaxError(t[i:i+30])
        o.append(m[1]); i=m.end()
    return o
CL={'(':')','[':']','{':'}','\\{':'\\}'}
class P:
    def __init__(s,t): s.t=lex(t); s.i=0
    def pk(s,k=0): return s.t[s.i+k] if s.i+k<len(s.t) else None
    def nx(s): s.i+=1; return s.t[s.i-1]
    def expr(s):
        a=None
        while True:
            c=s.pk()
            if c in('+','-'):
                s.nx(); b=s.term(); a=(c,a if a else ('n','0'),b)
            elif a is None: a=s.term()
            else: return a
    def term(s):
        a=s.fac()
        while True:
            c=s.pk()
            if c=='*': s.nx(); a=('*',a,s.fac())
            elif c=='/': s.nx(); a=('/',a,s.fac())
            elif c is None or c in(')',']','}','\\}','+','-','=',',',';','|'): return a
            else: a=('*',a,s.fac())
    def grp(s):
        o=s.nx(); a=s.expr(); c=s.nx()
        if c not in(CL[o],')',']','\\}'): raise SyntaxError(f'{o}..{c} at {s.i}: '+' '.join(s.t[max(0,s.i-12):s.i+3]))
        return a
    def brace(s):
        if s.pk()=='{': return s.grp()
        return s.atom()
    def fac(s):
        if s.pk()=='-': s.nx(); return ('-',('n','0'),s.fac())
        a=s.atom()
        while s.pk()=='^': s.nx(); a=('^',a,s.brace())
        return a
    def sub(s):
        if s.pk()!='_': return ''
        s.nx()
        if s.pk()=='{':
            s.nx(); r=''; 
            while s.pk()!='}': r+=s.nx().strip('\\')
            s.nx(); return '_'+r
        return '_'+s.nx().strip('\\')
    def args(s):
        s.nx(); r=[s.expr()]
        while s.pk() in(',',';','|'): s.nx(); r.append(s.expr())
        s.nx(); return r
    def atom(s):
        c=s.nx()
        if c in CL: s.i-=1; return s.grp()
        if c[0].isdigit(): return ('n',c)
        n=c.strip('\\')
        if n in('frac','dfrac','tfrac'): a=s.brace(); return ('/',a,s.brace())
        if n=='sqrt': return ('f','sqrt',[s.brace()])
        if n=='gq': x=s.grp(); return ('/',('f','Gamma',[x]),('f','Gamma',[('-',('n','1'),x)]))          # Gamma(x)/Gamma(1 - x)
        if n=='Bt': x,y=s.args(); return ('/',('*',('f','Gamma',[x]),('f','Gamma',[y])),('f','Gamma',[('+',x,y)]))
        if n=='FD': return ('f','lauricella',s.args())          # a, b_1 .. b_n, c, z_1 .. z_n
        if n=='det' and s.pk() in ('(','{'): return ('f','det',[s.grp()])
        if n in('jsn','jcn','jdn','incF','incE','incP','jacp'): return ('f',n,s.args())          # Jacobi's functions (u, k^2), Legendre's integrals (phi, k^2), (phi, n, k^2); P_n^(a,b)(z)
        if n=='hyp': return ('f','hyp2f1',s.args())
        if n in('ellK','ellE'): return ('f',n,s.args())
        if n=='F' and s.pk()=='_' : s.sub(); return ('f','appellf1',s.args())
        if n=='Pi' and s.pk()=='(': return ('f','Pi',s.args())
        if n=='P' and s.pk()=='_' : s.nx(); i=s.brace(); return ('f','legendre',[i]+s.args())
        if n=='e' and s.pk()=='^': s.nx(); return ('f','exp',[s.brace()])
        if n in FN:
            p=None
            if s.pk()=='^': s.nx(); p=s.brace()
            if s.pk() in('(','[','\\{','{'): a=s.grp()
            else:
                a=s.atom()
                while a[0]=='n' and n!='log' and s.pk() and s.pk() not in(')',']','}','\\}','+','-','=',',',';','|','*','/'): a=('*',a,s.atom())
                if s.pk()=='/' and a[0]=='v' : s.nx(); a=('/',a,s.atom())
            a=('f',n,[a]); return ('^',a,p) if p else a
        return ('v',n+s.sub())
def parse(t):
    p=P(t); a=p.expr()
    if p.i!=len(p.t): raise SyntaxError('left over: '+' '.join(p.t[p.i-5:p.i+10]))
    return a
def ev(a,e):
    k=a[0]
    if k=='n': return mpf(a[1])
    if k=='v': return e[a[1]] if a[1]!='pi' else +pi
    if k=='f':
        x=[ev(b,e) for b in a[2]]; f=a[1]
        return {'sqrt':sqrt,'hyp2f1':hyp2f1,'ellK':ellipk,'ellE':ellipe,'appellf1':appellf1,'legendre':legendre,'Pi':ellippi}.get(f,FN.get(f))(*x)
    x,y=ev(a[1],e),ev(a[2],e)
    return x+y if k=='+' else x-y if k=='-' else x*y if k=='*' else x/y if k=='/' else x**y
def names(a):
    return {a[1]} if a[0]=='v' else set() if a[0]=='n' else set().union(*[names(b) for b in (a[2] if a[0]=='f' else a[1:])])
def text(pid,base): return open(f'{base}/{pid}.txt').read()
def grab(t,a,b,after=None,inc=False):
    i=t.index(after) if after else 0
    i=t.index(a,i)+(0 if inc else len(a)); return t[i:t.index(b,i)]
