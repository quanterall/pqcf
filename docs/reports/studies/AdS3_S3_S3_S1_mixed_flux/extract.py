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

# 2209.07379: the derivatives are names
D = [('?g_0^{\'2}', '\\gz ^2'), ('?g_1^{\'2}', '\\go ^2'), ('?f_1^{\'2}', '\\fo ^2'), ('?f_2^{\'2}', '\\ft ^2'), ('?g_0^{\'}', '\\gz '), ('?g_1^{\'}', '\\go '), ('?f_1^{\'}', '\\fo '), ('?f_2^{\'}', '\\ft '),
     ('?\\tilde{\\Lambda}', '\\Lam '), ('?\\Lambda_1', '\\Lam ')]
WR = [('?z_1z_0^{\'}-z_0z_1^{\'}', '\\wr '), ('?r_1r_2^{\'}-r_2r_1^{\'}', '\\wr '), ('?r_3r_4^{\'}-r_4r_3^{\'}', '\\wr '), ('?\\Bigg', ''), ('?(r_3^2}', 'r_3^2}')]
PR = [('?r_1^{\\prime 2}', '\\rpo '), ('?r_2^{\\prime 2}', '\\rpt '), ('?f_1^{\\prime 2}', '\\fo ^2'), ('?f_2^{\\prime 2}', '\\ft ^2'), ('?\\psi^{\\prime 2}', '\\ps ^2'), ('?f_1^\\prime', '\\fo '), ('?f_2^\\prime', '\\ft '), ('?\\psi^ \\prime', '\\ps '), ('?\\psi^{\\prime}', '\\ps ')]
# 1502.05203
R = [('?r_1 r\'_2-r\'_1 r_2', '\\wr '), ('?z_1 z\'_0-z\'_1 z_0', '\\wr '), ('?\\bar{I}_1', '\\Ib '), ('?\\bar{F}_1', '\\Fb '), ('?\\bar{m}_1', '\\mo '), ('?\\bar{m}_2', '\\mt '), ('?\\bar{k}_1', '\\ko '), ('?\\alpha^{\'2}_i', ''),
     ('?\\hbox{K} (\\kappa)', '\\ellK (\\kappa)'), ('?\\hbox{E} (\\kappa)', '\\ellE (\\kappa)'), ('?\\hbox{K} (\\kappa )', '\\ellK (\\kappa)'), ('?\\hbox{E}(\\kappa)', '\\ellE (\\kappa)'), ('?\\hbox{K}(\\kappa)', '\\ellK (\\kappa)'), ('?\\hbox{K} (\\kappa)', '\\ellK (\\kappa)'),
     ('?\\hbox{K}  (\\nu)', '\\ellK (\\nu)'), ('?\\hbox{K} (\\nu)', '\\ellK (\\nu)'), ('?\\hbox{E} (\\nu)', '\\ellE (\\nu)'), ('?\\left(', '('), ('?\\right)', ')'), ('?\\notag', ''), ('?\\omega^{\\prime 2}', '\\op ^2'), ('?\\omega^{\\prime 3}', '\\op ^3'), ('?\\omega ^{\\prime 2}', '\\op ^2'), ('?\\omega ^{\\prime 3}', '\\op ^3'), ('?\\omega\'', '\\op '), ('?\\sqrt{\\lambda}', '(1)'), ('?\\lambda', '(1)')]
# 1901.00530, 1311.1794
V = [('?\\frac12', '\\frac{1}{2}'), ('?\\fc2', '\\frac{1}{\\cv ^2}'), ('?\\c2', '\\cv ^2'), ('?\\s2', '\\sv ^2'), ('?\\sech{U}', '\\frac{1}{\\cosh U}'), ('?\\pp', ' \\pw '), ('?\\hh', ' \\hs '), ('?\\hv', ' \\hs '), ('?\\cX', '\\XX '), ('?\\cT', '\\TT '), ('?\\tfrac', '\\frac'), ('?\\arccot', '\\arccotx '), ('?\\Delta\\phi_1', '\\pw '),
     ('?\\Delta \\phi_1', '\\pw '), ('?\\tilde \\kp', '\\bs '), ('?\\al', '\\rho '), ('?\\amb', '1'), ('?\\ccc', '1'), ('?\\MM', '\\Mm '), ('?\\!', ''), ('?\\,', ''), ('?\\ ', ' ')]
# 1405.6087
G = [('?\\Bigl', ''), ('?\\Bigr', ''), ('?\\mathcal{E}', '\\Es '), ('?\\mathcal{S}', '\\Ss '), ('?\\mathcal{J}', '\\Js '), ('?\\mathcal{K}', '\\Ks '), ('?\\tilde{\\Js }', '\\Jt '), ('?\\varkappa', '\\vk '), ('?\\,', '')]
BR = [('?\\bigl', ''), ('?\\bigr', ''), ('?\\!', ''), ('?\\cos^2\\varphi', '\\cv ^2'), ('?\\k ', '\\kk '), ('?|m_j|', 'm'), ('?\\,', ' ')]
CS = '\\label{sec:circular-string}'; GM = '\\label{sec:giant-magnon}'; NS = '\\subsection{Solutions with pure NS-NS flux}'; A3 = '\\section{Spinning strings in $AdS_3$}'; SP = '\\section{Rotating string solutions}'
RULES = {
'1506.00218': [
 ('Bads', 'B =&\n', '    ', ' \\bigl( z_1 dz_2', BR), ('Bp', 'B =&', '&+\n', ' \\bigl( y_3 dy_4', BR), ('Bm', 'wedge d\\phi_5 \\\\', '&+\n', ' \\bigl( x_6 dx_7', BR),
 ('Ep', '\\k=\\frac{q', 'E_p = ', ' .', BR), ('wL', '\\omega_{\\sL}(p,m_j) &', '= ', ',\n', BR), ('wR', '\\omega_{\\sR}(p,m_j) &', '= ', ',\n', BR)],
'2209.07379': [
 ('Btp', 'are calculated from (\\ref{NSNS})', 'B_{t\\phi}=', ',\\\\', [('\\sinh^2{\\rho}', '\\shr ^2')]), ('B23', 'are calculated from (\\ref{NSNS})', 'B_{\\beta_2\\beta_3}=', ',\\\\', [('\\cos^2{\\beta_1}', '\\cos^2(\\beta_1)')]), ('B56', 'are calculated from (\\ref{NSNS})', 'B_{\\beta_5\\beta_6}=', '.\n', [('\\cos^2{\\beta_4}', '\\cos^2(\\beta_4)')]),
 ('z0pp', 'z_0^{\'\'}=', '', ',\n', D), ('z1pp', 'z_1^{\'\'}=', '', ',\n', D), ('g0', 'satisfy the relations', 'g_0^{\'}=', ',\n', D), ('g1', '\\label{adsequation3}', 'g_1^{\'}=', ', \n', D),
 ('r1pp', 'r_1^{\'\'}=', '', ',\n', D), ('r2pp', 'r_2^{\'\'}=', '', '.\n', D), ('f1', '', 'f_1^{\'}=', '\n', D), ('f2', '', 'f_2^{\'}=', '\n', D),
 ('I1', 'deformed Uhlenbeck integrals of motion as', '\\bar I_1=', ',\n', WR), ('I2', 'respectively.', '\\bar I_2=', ',\n', WR), ('I4', '&\\Bigg[(\\alpha_1^2 - \\alpha_2^2)^2 (r_1r_2', '\\bar I_4=', '.\n', WR),
 ('vir1', 'first and second Virasoro constraints we get', '\\begin{split}', '=\\omega_0', PR), ('vir2l', '\\label{firstvirasoro}', '\\begin{split}', '=-', PR), ('vir2r', '\\label{firstvirasoro}', '=-', '.\n', PR), ('vir3', 'in (\\ref{firstvirasoro}) we get', '\\begin{split}', '=\\omega_0', PR),
 ('r2p2', 'which can also be written as', '(1-\\alpha_2^2)^2r_2^{\\prime 2}=', '.\n', [('?\\Bigg', '')]), ('yp2', '\\begin{split}\n          (1-\\alpha_2^2)^2&y^{\' 2}=', '', ',  \n', [('?\\Bigg', '')]),
 ('Py', 'for the polynomial $P(y)$ is given as', '&P(y)=', '\n       \\end{split}'), ('ay', 'determined by the parameter as', 'a\\equiv ', '=\\frac'), ('v22', 'in terms of the roots $y_1,y_2,y_3$ are', 'v_2^2=', ',~~'), ('v12', 'in terms of the roots $y_1,y_2,y_3$ are', '~~v_1^2=', '\n')],
'1502.05203': [
 ('a1', 'can be easily integrated once', '\\alpha_i\' = ', ' \\ , \\quad i', [('v_i', 'v_1'), ('\\epsilon_{ij} \\omega_j', '\\omega_2'), ('r_i^2', 'r_1^2')]), ('a2', 'can be easily integrated once', '\\alpha_i\' = ', ' \\ , \\quad i', [('v_i + q', 'v_2 - q'), ('\\epsilon_{ij} \\omega_j', '\\omega_1'), ('r_i^2', 'r_2^2')]),
 ('Ib', 'deformation of the Uhlenbeck constant is given by', '\\bar{I}_1 = ', ' \\ .\n', R), ('H', 'the integrals of motion $v_i$,\n\\be\nH = \\frac {1}{2} \\sum_{i=1}^2 \\big[ \\omega_i^2 \\bar', '{I}_i + v_i^2 \\big] +', ' \\ .\n', R),
 ('P3', 'is the third order polynomial', '& = ', ' = (1-q^2 ) \\prod', R), ('kap', 'where the elliptic modulus is given by $\\kappa', ' = ', '$'), ('m1', 'and performing the integration we find', ' = ', ' \\ ,', R), ('m2', 'that we can integrate to get', ' = ', ' \\ .', R),
 ('J1', 'and therefore', '} = ', ' \\ .\n', R), ('J2', 'after integration we conclude that', '} = ', ' \\ .\n', R),
 ('om2', 'where $\\omega^2$ is', '\\omega^2 = ', ' \\ .', R), ('E2q1', 'as a function of the winding numbers and the total momentum', 'E^2 = ', ' \\ .', R),
 ('b1', 'and the equations for the angles are', '\\beta \'_a = ', ' \\ , ', [('u_a + q z_1^2 \\varepsilon_{ab} w_b', 'u_1 + q z_1^2 w_0'), ('g^{aa} z_a^2', 'z_1^2')]), ('b0', 'and the equations for the angles are', '\\beta \'_a = ', ' \\ , ', [('u_a + q z_1^2 \\varepsilon_{ab} w_b', 'u_0 - q z_1^2 w_1'), ('g^{aa} z_a^2', '(-z_0^2)')]),
 ('Fb', A3, '\\bar{F}_1=', ' \\ .\n', R), ('Q3', 'where $Q_3(\\mu)$ is the third order polynomial', '& = ', ' = (1-q^2 ) \\prod', R), ('k1', 'Performing the integration we find', '= ', ' \\ .', R),
 ('E', A3, '\\frac{E} {\\sqrt{\\lambda}} = ', ' \\ .', R), ('S', A3, '\\frac{S} {\\sqrt{\\lambda}} =', ' \\ .', R), ('Sq1', 'the spin can be written as', '\\sqrt{\\lambda} \\, ', ' \\ ,', R), ('Eq1', 'while the energy is given by', '\\sqrt{\\lambda} \\, ', ' \\ .', R)],
'1311.1794': [
 ('b', '\\la{324}', '&\\tilde \\kp = ', ' \\ .', V), ('EJ', '\\begin{align}\\label{334}', '& = ', '\n+\\frac12', V), ('J2', '\\la{3344}', 'J_2 &= \\MM + ', ' \\ ,', V), ('M', '\\la{3344}', '\\MM = ', '\n\\ ,', V), ('disp', '\\la{3355}', 'E-J_1 = ', ' \\ ,', V),
 ('Ecirc', 'The expression for energy then takes the form', '\\kappa = ', '\\ ,', [('\\amb ', ''), ('?\\hh', ' \\hs '), ('?\\pi', '\\pi ')])],
'1901.00530': [
 ('b', '\\label{magnon:pWithRhoU}', 'b  =', ' .', V), ('EJ', 'to keep the difference $E-J_1$ finite', '&=', ' ,', V), ('M', 'to keep the difference $E-J_1$ finite', 'M = ', ' .', V), ('disp', '\\label{magnon:dispersion}', '= ', ' .', V),
 ('EJs', 'and with these the giant magnon has', '&= ', ' ,', V), ('J2s', 'and with these the giant magnon has', 'J_2 &= ', ' , ', [('M', '\\Mm ')] + V), ('disps', 'The dispersion relation is therefore', 'E - J_1 = ', ' .\n', V), ('AB', '\\label{ABVirasoro}', '', ' = 1', V)],
'1405.6087': [
 ('w2', CS, 'w^2 = ', ', \\\\', G), ('Om', CS, '\\Omega = ', ',\n', G), ('E2', CS, '\\mathcal{E}^2 = ', '.\n', G), ('E2c', CS, 'so that $\\mathcal{E}^2 = ', '$', G),
 ('M', GM, 'M = S - K &= ', ' ,', [('?\\bigl', ''), ('?\\bigr', ''), ('-i\\kappa', '\\mi \\kappa')]), ('disp', GM, 'D - J = ', ' .', G), ('delta', GM, '\\delta = ', '\n\\end{equation}', G), ('phi', GM, '\\phi = ', ' .', G + [('?\\pi n', '0')]), ('fin', GM, '\\begin{multline}\\label{eq:finite-size-magnon-energy}\n  D - J = ', ' .\n', G)]}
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
