"""formulas.config from the LaTeX sources of the papers compared in this study: {"ID name", LaTeX, tree}. Needed only to regenerate the file.

    python3 extract.py SRC        SRC/ID/*.tex: the sources, as arXiv distributes them (https://arxiv.org/e-print/ID)

A rule is (name, text before the formula, start, end[, replacements])."""
import pathlib, re, sys
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[3] / 'comparison' / 'bozhilov'))
from extract import erl, entry
from texpr import parse

def tree(a):                                    # the functions that the kernel does not have
    if a[0] == 'f' and a[1] in ('sec', 'cot'):
        x = a[2]; return ('/', ('n', '1') if a[1] == 'sec' else ('f', 'cos', x), ('f', 'cos' if a[1] == 'sec' else 'sin', x))
    if a[0] == 'f': return ('f', a[1], [tree(b) for b in a[2]])
    return a if a[0] in 'nv' else (a[0],) + tuple(tree(b) for b in a[1:])

# K, E, Pi of the appendix have an imaginary modulus here: their values are put in as numbers KK, EE, PP, and the characteristic n is read by itself
MOD = '\\sqrt{\\frac{y_1(y_2-y_3)}{y_3(y_2-y_1)}'
A = [('?K\\left[' + MOD + ' }\\right]', '\\KK '), ('?E\\left[' + MOD + ' }\\right]', '\\EE ')]
B = [('?F_%d' % i, '\\F%s ' % 'abcdef'[i - 1]) for i in range(1, 7)]
RULES = {
'2209.07379': [
 ('Py', 'for the polynomial $P(y)$ is given as', '&P(y)=', '\n       \\end{split}'), ('ay', 'determined by the parameter as', 'a\\equiv ', '=\\frac'),
 ('y1', 'we can write $y_1$ in terms of $y_2$ and $y_3$ as', 'y_1=', '.\n'), ('v22', 'in terms of the roots $y_1,y_2,y_3$ are', 'v_2^2=', ',~~'), ('v12', 'in terms of the roots $y_1,y_2,y_3$ are', '~~v_1^2=', '\n'),
 ('per', 'So we replace $\\int d\\xi$ by', '}{y\'}=', ',\n', B), ('m', 'Now we will find the winding number $m$ defined in', 'm=', '.\n', B), ('vir', 'using the second virasoro constraint (\\ref{secondconstraint}) as', '\\begin{equation}', '=-\\alpha_2', B),
 ('m2', 'using the condition given in (\\ref{zerowinding}) as', '\\begin{equation}', '=0.', B), ('J1', 'in terms of Jacobi Elliptic integrals are as', '{n}&=', ',~~', B), ('J2', 'in terms of Jacobi Elliptic integrals are as', '\\mathcal{J}_2}{n}=', '\\\\', B),
 ('E', 'in terms of Jacobi Elliptic integrals are as', '\\frac{\\pi\\mathcal E}{n}=', ',~~', B), ('J', 'in terms of Jacobi Elliptic integrals are as', '\\mathcal J}{n}=', '.\n', B), ('dphi', 'which in turn gives the expression for $\\Delta \\phi_2$ as', '\\right)=', '.\n', B),
 ('slope', 'Solving the above equation we get,', '\\bigg|_{y=y_2}=', '\\Bigg|_{y=y_2}', [('\\cfrac', '\\frac'), ('P(y)', '\\Pp ')]), ('m43', 'This can be done by solving for $\\alpha_2$ in', 'm=', '\n', B),
 ('F1', 'takes the form of the elliptic integrals as follows', '&F_1=', ',\\\\', A), ('F2', 'takes the form of the elliptic integrals as follows', '&F_2=', ',\\\\', A), ('F3', 'takes the form of the elliptic integrals as follows', '&F_3=', '\n', A),
 ('F4', 'On solving the above integrals', 'F_4(y_2,y_3)=', '\\Pi'), ('F4n', 'On solving the above integrals', '\\Pi\\left[', ',\\sqrt'), ('F5', 'F_5(y_2,y_3)', '=', '\\Pi'), ('F5n', 'F_5(y_2,y_3)', '\\Pi\\left[', ',\\sqrt'), ('F6', 'F_6(y_2,y_3)', '=', '\\Pi'), ('F6n', 'F_6(y_2,y_3)', '\\Pi\\left[', ',\\sqrt')],
'hep-th_0607044': [
 ('mu', 'The equations of motion for $\\mu_a$ are easily integrated', '= ', '\\ , \n', [('C_a', 'C_1'), ('\\rr_a^2', 'r_1^2'), ('\\omega_a', '\\omega_1')]), ('H', 'The constraints are satisfied if', 'H =  ', ' \\kappa^2')]}
def number(t, pos):
    """the number of the equation at a position, counted per section as LaTeX does it"""
    sec, eq, sub, app = 0, 0, None, False; start = t.index('\\begin{document}')
    ONE, MANY = ('equation', 'multline'), ('align', 'eqnarray', 'gather'); tok = re.compile(r'\\(section|appendix|begin|end|be|ee|bea|eea)(?![a-zA-Z])(\*?)(?:\{([a-z]+)(\*?)\}|[\[{])?')
    stack = []; row = start
    for m in tok.finditer(t, start):
        k, env, star = m[1], m[3], m[4]
        if k == 'begin' and env in ONE + MANY + ('subequations',) or k in ('be', 'bea'): stack.append((env if k == 'begin' else 'equation', star or '', m.end()))
        elif k == 'end' and env in ONE + MANY + ('subequations',) or k in ('ee', 'eea'):
            e, st, i = stack.pop(); insub = any(x[0] == 'subequations' for x in stack)
            if e == 'subequations': eq += 1; sub = None; continue
            if st: continue
            if e in ONE:
                n = [(i, m.start())] if '\\nonumber' not in t[i:m.start()] and '\\notag' not in t[i:m.start()] else []
            else:
                n = []; j = i; dep = 0
                for q in re.finditer(r'\\begin\{|\\end\{|\\\\', t[i:m.start()]):
                    if q[0] == '\\begin{': dep += 1
                    elif q[0] == '\\end{': dep -= 1
                    elif dep == 0: n.append((j, i + q.start())); j = i + q.end()
                n.append((j, m.start())); n = [(a, b) for a, b in n if not re.search(r'\\(nonumber|notag|no)(?![a-zA-Z])', t[a:b]) and t[a:b].strip()]
            for a, b in n:
                if insub: sub = chr(ord(sub) + 1) if sub else 'a'
                else: eq += 1
                if pos <= b: return f'{app and chr(64 + sec) or sec}.{eq + 1 if insub else eq}{sub if insub else ""}'
        elif k == 'appendix': app, sec, eq = True, 0, 0
        elif k == 'section' and not m[2]: sec += 1; eq = 0
    return '?'

def main(src):
    nums = []; out = ['%% -*- coding: utf-8 -*- made by extract.py from the LaTeX of the papers\n']
    for pid, rules in RULES.items():
        t = '\n'.join(re.sub(r'(?m)(?<!\\)%.*$', '', p.read_text(encoding='utf8', errors='replace')) for p in sorted(pathlib.Path(src, pid).glob('*.tex')))
        for name, after, start, end, *rep in rules:
            try:
                i = t.index(after) + len(after); i = t.index(start, i) + len(start); s0 = s = t[i:t.index(end, i)]
                where = number(t, i)
                for a, b in (rep[0] if rep else []):
                    if a[0] == '?': a = a[1:]
                    elif a not in s: raise ValueError('not found: ' + a)
                    s = re.sub(re.escape(a) + (r'(?![a-zA-Z])' if a[-1].isalpha() and a[0] == '\\' else ''), lambda _: b, s)
                nums.append((pid, name, where)); out.append(entry(pid + ' ' + name, s0, erl(tree(parse(s)))))
            except Exception as e: print('FAILED', pid, name, repr(e)[:200], repr(locals().get('s', ''))[:300])
    (HERE / 'formulas.config').write_text(''.join(out), encoding='utf8'); print(len(out) - 1, 'formulas'); print(*nums, sep='\n')
if __name__ == '__main__': main(sys.argv[1])
