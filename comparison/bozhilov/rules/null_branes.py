"""Rules for hep-th/9904208, hep-th/9909092, hep-th/9911210 and hep-th/0108162: null p-branes in curved backgrounds, written with single spaces (FLAT). The papers write the same general
formulas with other letters: x^mu or X^M, multipliers mu^j or lambda^j. Tensors (einstein.py): Dx_M = (d_0 - lambda^j d_j) X^M, Xm_{M P} = d_P X^M with P, Q = 0, 1, 2, Vd_P = V^P, Pa_K = the
derivatives of the two brackets in the equation of motion, Dd_K = d_P(V^P V^Q d_Q X^K), Dq_K = (d_0 - lambda^j d_j)^2 X^K, gI = the inverse metric, dI_{K M N} = d_K g^{MN}, Pm_M = p_M. The ghosts: Ph = P_j, Pz = P_0,
dPz, dP_{i j} = d_j P_i, eh = eta^j, ez = eta^0, dez, dE_{i j} = d_j eta^i, dv = d_j eta^j; in Omega the first eta has the letters F, the second S."""
import re
from rules.strings_d import flat, RULES as QD
from rules.probe_strings import RULES as QP
FLAT = True
E = '.\\ea'
BIG = [('?\\%s%s' % (b, s), '') for b in ('biggl', 'biggr', 'Biggl', 'Biggr', 'bigl', 'bigr', 'Bigl', 'Bigr') for s in ('',)] + [('?\\left.\\right.', '')]
NL = [('?+ \\\\ \\nl +', '+'), ('?\\\\ \\nl &&', ''), ('?\\\\ \\nl', ''), ('?&&', ''), ('?\\nl', ''), ('?\\\\', '')]
# ---------------------------------------------------------------- the general part; A, B: x^mu, mu^j; C: x^M, lambda^a; D: X^M, lambda^j
def gen(p):
    X, L = {'A': ('x', '\\mu'), 'B': ('x', '\\mu'), 'C': ('x', '\\lambda'), 'D': ('X', '\\lambda')}[p]
    I = {'\\mu': 'M', '\\nu': 'N', '\\lambda': 'L', '\\rho': 'S'} if p in 'AB' else {k: k for k in 'MNKL'}
    wv = {'J': 'P', 'K': 'Q'} if p in 'AB' else {'m': 'P', 'n': 'Q'}
    ops = [(a, b) for a, b in (('j', '\\pj'), ('k', '\\pk'), ('j', '\\p_j'), ('k', '\\p_k'), ('a', '\\p_a'), ('b', '\\p_b'), ('a', '\\pa'))]
    Df = lambda s: '(\\pu-%s^{%s}%s)' % (L, s[0], s[1]); Dg = lambda s: '(\\pu-%s^%s%s)' % (L, s[0], s[1])
    T = list(BIG) + [('?(x)', ''), ('?(X)', '')]
    for i, o in I.items():
        for v in ('^%s' % i, '^{%s}' % i):
            T += [('~%s%s%s%s' % (D(s), D(t), X, v), '\\Dq_{%s}' % o) for D in (Df, Dg) for s, t in ((ops[0], ops[1]), (ops[5 - 1], ops[5]), (ops[2], ops[3]))] + [('~%s^2 %s%s' % (D(s), X, v), '\\Dq_{%s}' % o) for D in (Df, Dg) for s in ops]
            T += [('~%s%s%s' % (D(s), X, v), '\\Dx_{%s}' % o) for D in (Df, Dg) for s in ops]
            T += [('~%s%s%s' % (d, X, v), '\\Xm_{%sj}' % o) for d in ('\\pj ', '\\pk ', '\\p_j ', '\\p_a ', '\\pa ')] + [('~%s %s%s' % (d, X, v), '\\Xm_{%s%s}' % (o, q)) for j, q in wv.items() for d in ('\\p_%s' % j, '\\p%s' % j)]
    T += [('~V^%s' % j, '\\Vd_{%s}' % q) for j, q in wv.items()]
    for i, o in I.items():
        for j, q in I.items():
            T += [('~g_{%s%s}' % (i, j), 'g_{%s%s}' % (o, q)), ('~g^{%s%s}' % (i, j), '\\gI_{%s%s}' % (o, q))] + [('~\\Gamma^{%s}_{%s%s}' % (k, i, j), '\\Gu_{%s%s%s}' % (c, o, q)) for k, c in I.items()] + [('~\\Gamma_{%s,%s%s}' % (k, i, j), '\\Gl_{%s%s%s}' % (c, o, q)) for k, c in I.items()]
    T += [('~P_%s' % i, '\\Pm_{%s}' % o) for i, o in I.items()] + [('~p_%s' % i, '\\Pm_{%s}' % o) for i, o in I.items()] + [('?%s^{0}' % L, '\\lz '), ('?%s^0' % L, '\\lz ')] + [('?%s^{%s}' % (L, j), '\\lambda^j') for j in 'jka'] + [('?%s^%s' % (L, j), '\\lambda^j') for j in 'jka'] + NL
    def r(n, after, start, end, *more, v=''): return (n, after, start, end, flat(list(more)) + T + [('#ein', v)])
    def ind(n, vals, *a): return [r(n + str(q), *a, v=v) for q, v in enumerate(vals.split())]
    up = {'A': 'L', 'B': 'L', 'C': 'K', 'D': 'L'}[p]
    def eqx(n, vals):       # the two brackets are derivatives of products, computed by differences: Pa
        return [(n + str(q), *AN['eqx'], T + [('?\\biggl', ''), *[('~\\pu[\\frac{1}{2\\lz}\\Dx_{%s}] -%s[\\frac{\\lambda^j}{2\\lz}\\Dx_{%s}]' % (up, q0, up), '\\Pa_{%s}' % up) for q0 in ('\\pj', '\\p_a')], ('#ein', v)]) for q, v in enumerate(vals.split())]
    AN = {'A': dict(eqx=('takes the form:', '\\label{eqx}', '= 0 .')), 'B': dict(eqx=('takes the form:', '\\label{eqx}', '= 0 .')), 'C': dict(eqx=('The Euler-Lagrange equation for', '\\label{eqx}', '= 0 ,')), 'D': dict(eqx=('Now the equation of motion for $X^N$ takes the form:', '\\ba\\nl', '= 0 .'))}[p]
    v2 = '%s0 %s1' % (up, up)
    out = [r('VL', '\\label{a}', {'A': '\\h L=', 'B': '\\h {\\cal L}=', 'C': '\\h {\\cal L}=', 'D': '{\\cal L}='}[p], ',' if p != 'D' else ',\\h\\h'), r('LL', '\\label{L}', '=\\frac', ', \\ea', ('{1}{4', '\\frac{1}{4')), r('V0', '\\label{L}', '=\\Biggl(', ', \\frac'), r('Vj', '\\label{L}', '=\\Biggl(-\\frac{1}{2\\sqrt{%s^0}},' % L, '\\Biggr)', v='j1'),
           *eqx('eqx', v2)]
    if p != 'C': out += [*ind('ev', v2, '(\\ref{a}) are:' if p != 'B' else 'the following equations of motion :', '\\ba\\nl', '= 0 ,\\\\', ('?\\pJ\\Bigl (V^J V^K \\pK x^{\\lambda}\\Bigr )', '\\Dd_{L}'), ('?\\p_m\\Bigl (V^m V^n \\p_n X^{L}\\Bigr )', '\\Dd_{L}')), r('evV', '(\\ref{a}) are:' if p != 'B' else 'the following equations of motion :', '= 0 ,\\\\ \\nl', ' = 0 ,', v='Q=1')]
    if p == 'D': out += [r('c0', 'give the constraints :', '\\ba\\nl', ' = 0 , \\\\'), r('cj', 'give the constraints :', '= 0 , \\\\ \\nl', ' = 0 .', v='j1')]
    elif p == 'A': out += [r('c0', '\\label{Tx1}', '\\label{Tx1}', ' = 0 , \\\\'), r('cj', '\\label{Tx1}', '= 0 , \\\\ \\nl', ' = 0 .', v='j1')]
    else: out += [r('c0', '\\label{Tx1}', '\\label{Tx1}', ' = 0 , \\\\'), r('cj', '\\label{Tx2}', '\\label{Tx2}', ' = 0 .', v='j1')]
    if p == 'D': out += [*ind('gf', 'L0 L1', '$\\lambda^m = constants$', '\\ba\\nl', '= 0 .')]
    else: out += ind('gf', v2, '\\label{eqxf}', '\\label{eqxf}', ' = 0 .')
    if p != 'C':
        t = {'A': ('\\label{Tpx}', 'T_0='), 'B': ('conjugated momentum', 'T_0='), 'D': ('\\label{Tpx}', 'T_0=')}[p]
        out += [r('T0', *t, '= 0'), r('Tj', t[0], 'T_j=', '= 0', v='j1'), r('Hc', 'linear combination of', 'd^p\\sigma\\bigl (', '\\bigr )', ('T_0', '\\Tz '), ('T_j', '\\Tj_{j}'), ('?\\Tj_{j}', '\\Dd_{j}')),
                r('b0j', '\\label {CA}', '&=& [', ']', ('T_0(\\ul \\sigma_1)', '\\ta '), ('T_0(\\ul \\sigma_2)', '\\tb ')), r('bjk', '\\label {CA}', 'T_{k}(\\ul \\sigma_2)\\}&=& [', ']', ('\\delta_{j}^{l}T_{k}(\\ul \\sigma_1)', '\\ta '), ('\\delta_{k}^{l}T_{j}(\\ul \\sigma_2)', '\\tb '))]
    return out
P0 = '{\\cal P}_0'
GH = [('~\\bigl (\\p_j%s\\bigr )' % P0, '\\dPz_{j}'), ('~\\bigl (\\p_k{\\cal P}_j\\bigr )', '\\dP_{ji}'), ('~{\\cal P}_k\\p_j\\eta^k', '\\Ph_{i}\\dE_{ij}'), ('~{\\cal P}_j', '\\Ph_{j}'), ('~' + P0, '\\Pz '), ('~\\p_j\\eta^j', '\\dv '), ('~\\p_k\\eta^k', '\\dv '), ('~\\p_j\\eta^0', '\\dez_{j}'), ('~\\eta^0', '\\ez '), ('~\\eta^j', '\\eh_{j}'), ('~\\eta^k', '\\eh_{i}')] + NL
def ghosts(p):
    J, L = {'A': ('J', '\\mu'), 'D': ('m', '\\lambda')}[p]
    pt = [('~(\\pj\\pu\\bar{\\eta_0})', '\\dPz_{j}'), ('~(\\p_k\\pu\\bar{\\eta_j})\\eta^k', '\\dP_{ji}\\eh_{i}'), ('~\\pu\\bar{\\eta_k}\\pj\\eta^k', '\\Ph_{i}\\dE_{ij}'), ('~\\pu\\bar{\\eta_j}', '\\Ph_{j}'), ('~\\pu\\bar{\\eta_0}', '\\Pz '), ('~\\pj\\eta^j', '\\dv '), ('~\\p_k\\eta^k', '\\dv '), ('~\\pj\\eta^0', '\\dez_{j}'), ('~\\eta^0', '\\ez '), ('~\\eta^j', '\\eh_{j}'), (L + '^0', '\\lz '), (L + '^j', '\\lambda^j')] + NL
    M = '\\label{O}'
    return [('Om', M, 'T_j\\eta^j+', '\\} , \\ea', [('~{\\cal P}_0 [', '\\Pz ['), ('~{\\cal P}_k(\\p_j\\eta^k)\\eta^j', '\\Ph_{i}\\Fe_{ij}\\Sv_{j}'), ('~(\\p_j\\eta^j)\\eta^0', '\\Fv \\Sz '), ('~(\\p_j\\eta^0)\\eta^j', '\\Fz_{j}\\Sv_{j}'), ('#ein', '')]),
            ('G0', 'manifest expressions for', 'T_0^{gh}&=&', ' , \\\\', GH + [('#ein', '')]), *[('G' + q, 'manifest expressions for', 'T_j^{gh}&=&', ' . \\ea', GH + [('#ein', 'j' + q)]) for q in '12'],
            ('GL', 'L_{GH}=-', '\\p_\\tau\\eta^j+', ' \\\\ \\nl +\\int', pt + [('#ein', '')]),
            ('GF', 'L_{GF}=\\frac', '{1}', '+ \\frac{1}{2\\rho_{(j)}}', [('{2\\rho_{(0)}}', '\\frac{1}{2\\rho }'), ('(\\p_\\tau %s^0-\\chi^0)' % L, '(\\md -\\chi )'), ('(\\p_\\tau %s_0-\\chi_0)' % L, '(\\md -\\chi )')])]
# ---------------------------------------------------------------- orbits in a stationary, axially symmetric metric in four dimensions
MET = [('~g_{%s}' % i, 'g_{%s}' % i) for i in ('00', '03', '33', '11', '22')] + [('~g^{%s}' % i, '\\%s ' % j) for i, j in (('00', 'hzz'), ('03', 'hzt'), ('33', 'htt'), ('11', 'hoo'), ('22', 'hww'))]
OR = BIG + [('?C^0 Mar', '\\Ca M a r'), ('?{(C^0)', '{(\\Ca )'), ('~C^0', '\\Ca '), ('~C^3', '\\Cb '), ('~C_{1}', 'C_1 '), ('?\\dot r^2', '\\rd '), ('?\\pm', ''), ('?\\mp', '-'), ('?\\int\\limits_{r_0}^{r}\\frac{dr}', '\\frac{1}'), ('?\\int\\limits_{r_0}^{r}dr', ''), ('?\\rho^2_{0}', '\\rho_0^2'), ('?\\rho_{0}^2', '\\rho_0^2'), ('?\\theta_{0}', '\\theta_0'), ('?&+&', '+'), ('?&-&', '-'), ('?W^{-1/2}', '\\frac{1}{\\sqrt{\\Wq }}'), ('?U^{-1/2}(r)', '\\frac{1}{\\sqrt{\\Wq }}'), ('?V^{-1/2}(r)', '\\frac{1}{\\sqrt{\\Wq }}'),
             ('~\\left(g_{22}^2 \\dot\\theta^2\\right)', '\\thq '), ('~\\bigl(g_{22}^2\\dot\\theta^2\\bigr)', '\\thq '), ('~(g_{22}^2\\dot\\theta^2)', '\\thq '), ('?\\cot^2\\theta_0', '\\frac{\\cos^2\\theta_0}{\\sin^2\\theta_0}'), ('?_{1/2}', ''), ('?]^{1/2}', ']^{1/2}')] + NL
def o(n, after, start, end, *more): return (n, after, start, end, flat(list(more)) + OR + MET)
G1 = [('~\\p_1 g_{%s}' % i, '\\dr%s ' % j) for i, j in (('00', 'zz'), ('03', 'zt'), ('33', 'tt'), ('11', 'oo'), ('22', 'ww'))] + [('~\\p_2 g_{%s}' % i, '\\dt%s ' % j) for i, j in (('00', 'zz'), ('03', 'zt'), ('33', 'tt'), ('11', 'oo'), ('22', 'ww'))] + \
     [('~\\Dj\\Dk x^1', '\\ro '), ('~\\Dj\\Dk x^2', '\\rt '), ('~\\Dj u^0', '\\au '), ('~\\Dj u^3', '\\av '), ('~\\dot u^0', '\\au '), ('~\\dot u^3', '\\av '), ('~\\ddot r', '\\ro '), ('~\\ddot\\theta', '\\rt '), ('~\\dot r^2', '\\xo^2'), ('~\\dot\\theta^2', '\\xt^2'), ('~\\dot r', '\\xo '), ('~\\dot\\theta', '\\xt ')] + \
     [('~%s x^%d' % (d, i), v) for d in ('\\Dj', '\\Dk') for i, v in ((1, '\\xo '), (2, '\\xt '))] + [('~\\Gamma^%d_{%s}' % (i, j), '\\GG_{%d%s}' % (i, j)) for i in range(4) for j in ('01', '02', '13', '23', '11', '12', '22', '00', '03', '33')] + [('~u^0', '\\uz '), ('~u^3', '\\ut ')]
FR = [('~\\pj x^0', '\\ya '), ('~\\pj x^1', '\\yb '), ('~\\pj x^2', '\\yc '), ('~\\pj x^3', '\\yd '), ('~\\pj f^0', '\\ya '), ('~\\pj f^3', '\\yd ')]
def m(n, after, start, end, *more): return (n, after, start, end, flat(list(more)) + BIG + FR + G1 + MET + NL)
def metric(k, after, seq): return [o(k + 'g' + i, after, s, e) for i, s, e in seq]
S4, Y1 = '\\label{l2}', '\\ba\\nl \\Dj u^0+2'
SEQ = [('l2a', 'in the form: \\ba\\nl', '\\Dj', ' = 0 ,', (' u^0+2', '\\au +2')), ('l2b', '\\Dj\\Dk x^1+', '\\Gamma^1_{11}', ' = 0 ,', ('\\Dj x^1\\Dk x^1+', '\\ro +\\Gamma^1_{11}\\Dj x^1\\Dk x^1+')), ('l2c', S4, S4, ' = 0 ,'), ('l2d', S4, '= 0 , \\\\ \\nl', ' = 0 ,\\\\'), ('l2e', S4, '= 0 ,\\\\ \\nl g_{11}', ' = 0 ,\\\\', ('\\Dj x^1\\Dk x^1+g', 'g_{11}\\Dj x^1\\Dk x^1+g')), ('l2f', S4, '= 0 ,\\\\ \\nl g_{11}\\Dk', ' = 0 , \\ea', (' x^1\\pj x^1', 'g_{11}\\Dk x^1\\pj x^1'))]
def gsc(k, after, a0, a3, ends):       # the four integrands of (GSC) after an anchor
    return [o(k + 'x', after, 't_0', ends[0], *a0), o(k + 'p', after, '\\varphi_{0}', ends[1], *a3), o(k + 'c', after, 'C_1(\\tau - \\tau_{0})', ends[2], ('&=&', ''), ('?\\pm', ''))]
def orb(k, after, t, r, th, ph): return [o(k + n, after, s, e) for n, s, e in (('td', *t), ('rd', *r), ('hd', *th), ('pd', *ph))]
MI, DS, SC, TN, KE = '{\\it Minkowski space-time}', '{\\it de Sitter space-time}', '{\\it Schwarzschild space-time}', '{\\it Taub-NUT space-time}', 'the {\\it Kerr space-time} with metric'
KM = [('00', 'g_{00}&=&', '\\h,\\h g_{11}'), ('11', 'g_{11}=', ', \\\\'), ('22', 'g_{22}&=&', ' \\h,\\h g_{33}'), ('33', 'g_{33}=', ' , \\\\'), ('03', 'g_{03}&=&', ' , \\ea')]
R2 = '\\label{r.2} \\dot r^2&=&'
RULES = {'hep-th/9904208': gen('A') + ghosts('A') + [m(*x) for x in SEQ] + [
  m('l01', '\\label{l01}', '\\label{l01}', ' = 0 ,'), m('l11', '\\label{l11}', '\\label{l11}', '=0 ,'), m('l21', '\\label{l21}', '\\label{l21}', '=0 ,'), m('l31', '\\label{l31}', '\\label{l31}', ' = 0 ,'), m('c11', '\\label{c11}', '\\label{c11}', ' = 0 ,'), m('c21', '\\label{c21}', '\\label{c21}', ' = 0 .'),
  o('Hq', 'u^0(\\tau)=-C_1', 'H = \\int\\Bigl(', '\\Bigr)', ('dg_{00}', '\\dzz '), ('dg_{03}', '\\dzt '), ('dg_{33}', '\\dtt ')), o('u0a', '\\ba\\nl u^0(\\tau)&=&', '&=&', '\\\\ \\nl'), o('u0b', '\\ba\\nl u^0(\\tau)&=&', '\\nl &=&', '=\\dot t'), o('u3a', '\\label{su3} u^3', '&=&', '\\\\ \\nl'), o('u3b', '\\label{su3} u^3', '\\nl &=&', '=\\dot\\varphi'), o('h', '\\label{su3}', 'h&=&', ' . \\ea'),
  o('r2a', R2, '&=&', ' \\\\ \\nl'), o('r2b', R2, '\\nl &=&', ' , \\\\ \\label{t.2}'), o('t2', '\\label{t.2}', '\\int\\limits^{\\theta}d\\theta', ', \\\\ \\nl G', ('g_{22}G\\frac{\\p h}{\\p\\theta}', '\\Gg \\dh '), ('h\\frac{\\p g_{22}G}{\\p\\theta}', 'h \\dGg ')), o('G', '\\label{t.2}', '\\nl G&=&', '. \\ea'),
  o('gx', 'one can integrate to obtain', '\\int\\limits_{r_0}^{r}dr', ' , \\\\ \\label{GSC}'), o('gp', '\\label{GSC}', '\\int\\limits_{r_0}^{r}dr', ' , \\\\'), o('gc', '\\label{GSC}', '\\int\\limits_{r_0}^{r}drW', ' ,\\\\', ('^{-1/2}', 'W^{-1/2}')), o('gW', '\\label{GSC}', 'W&=&', ' , \\\\'),
  o('mg00', MI, 'g_{00}=', ',\\h'), o('mg11', MI, 'g_{11}=', ',\\h'), o('mg22', MI, 'g_{22}=', ',\\h'), o('mg33', MI, 'g_{33}=', ' , \\ea'), *orb('m', MI, ('\\dot t&=&', ' ,\\\\'), ('\\dot r^2&=&', ' ,\\\\'), ('\\dot\\theta^2&=&', ' , \\\\'), ('\\dot\\varphi&=&', ' . \\ea')),
  o('mx', MI, '+ t_0', ' , \\\\ \\nl x^3'), o('mp', MI, '+ \\varphi_{0}', ' , \\\\ \\nl C_1'), o('mc', MI, 'C_1(\\tau - \\tau_{0}) &=&', ' . \\ea'),
  o('dg00', DS, 'g_{00}=', ', g_{11}'), o('dg11', DS, 'g_{11}=', ', g_{22}'), o('dg22', DS, 'g_{22}=', ', g_{33}'), o('dg33', DS, 'g_{33}=', ' , \\ea'), *orb('d', DS, ('\\dot t&=&', ' ,\\\\'), ('\\dot r^2&=&', ' , \\\\'), ('\\dot\\theta^2&=&', ' , \\\\'), ('\\dot\\varphi&=&', ' , \\ea')),
  o('dx', DS, '+ t_0 \\\\ \\nl', ' , \\\\ \\nl x^3', ('&\\mp&', '-')), o('dp', DS, '+ \\varphi_{0} \\\\ \\nl', ' , \\\\ \\nl C_1', ('&\\mp&', '-')), o('dc', DS, 'C_1(\\tau - \\tau_{0}) &=&', ' . \\ea'),
  o('sg00', SC, 'g_{00}&=&', ' \\h,\\h'), o('sg11', SC, 'g_{11}=', ' , \\\\'), o('sg22', SC, 'g_{22}&=&', ' \\h,\\h'), o('sg33', SC, 'g_{33} =', ' , \\ea'), *orb('s', SC, ('\\dot t&=&', ' ,\\\\'), ('\\dot r^2&=&', ' , \\\\'), ('\\dot\\theta^2&=&', ' , \\\\'), ('\\dot\\varphi&=&', ' . \\ea')),
  o('sx', SC, '+ t_0 \\\\ \\nl', ' , \\\\ \\nl x^3', ('&\\mp&', '-'), ('\\theta_0]^{1/2}', '\\theta_0\\bigr]^{1/2}')), o('sp', SC, '+ \\varphi_{0} \\\\ \\nl', ' , \\\\ \\nl C_1', ('&\\mp&', '-')), o('sc', SC, 'C_1(\\tau - \\tau_{0}) &=&', ' . \\ea'),
  o('tg00', TN, 'g_{00}=', '\\h,\\h g_{11}'), o('tg11', TN, 'g_{11}=', '\\h,\\h g_{22}'), o('tg22', TN, 'g_{22}=', ' ,\\\\'), o('tg33', TN, 'g_{33}=', '\\h,\\h g_{03}'), o('tg03', TN, 'g_{03}=', ' , \\\\'), o('tdel', TN, '\\delta(r)=', '\\h,\\h'), o('tR', TN, 'R^2(r)=', ' , \\ea'),
  *orb('t', TN, ('\\dot t&=&', ', \\\\ \\nl R^4'), ('\\dot r^2&=&', ', \\\\ \\nl R^4'), ('\\dot\\theta^2&=&', ', \\\\ \\nl'), ('\\dot \\varphi&=&', '. \\ea')), o('tx', TN, '&\\pm&\\int', ' , \\\\ \\nl x^3', ('\\limits_{r_0}^{r}dr', '')), o('tp', TN, '+ \\varphi_{0} \\\\ \\nl', ' ,\\\\ \\nl C_1', ('&\\pm&', '')), o('tc', TN, 'C_1(\\tau - \\tau_{0})&=&', ' ,\\ea'), o('tU', TN, 'U(r)=', ' . \\ea'),
  *metric('k', KE, KM), o('krh', KE, '\\rho^2=', ' \\h,\\h'), o('kDe', KE, '\\Delta=', ' , \\ea'), *orb('k', KE, ('\\dot t&=&', ' , \\\\ \\nl \\rho^4'), ('\\dot r^2&=&', ' , \\\\ \\nl'), ('\\dot\\theta^2&=&', ' \\\\ \\nl'), ('\\dot\\varphi&=&', ' . \\ea')),
  o('kx', KE, '&\\pm&\\int', ' ,\\\\ \\label{K}', ('\\limits_{r_0}^{r}dr', ''), ('\\Bigl\\{', '['), ('\\Bigr\\}', ']')), o('kp', '\\label{K}', '+ \\varphi_{0} \\\\ \\nl', ' ,\\\\ \\nl C_1', ('&\\pm&', '')), o('kc', '\\label{K}', 'C_1(\\tau - \\tau_{0})&=&', ' ,\\\\'), o('kV', '\\label{K}', 'V(r)&=&', ' ,\\\\ \\nl \\rho')]}
# ---------------------------------------------------------------- the Demianski-Newman metric
DN, Q0 = 'are zero) \\cite{KSMH80}:', '\\frac{2(Mr+l)a\\sin^2\\theta_0 + 2{\\cal R}^{2}l\\cos\\theta_0}'
UU = [('?\\exp(+2U)', '\\eU '), ('?\\exp(-2U)', '\\frac{1}{\\eU }'), ('?\\exp(+2U_0)', '\\eU '), ('?\\exp(-2U_0)', '\\frac{1}{\\eU }'), ('?\\exp(+4U_0)', '\\eU^2'), ('?{\\cal R}^{2}', '\\RR '), ('?{\\cal R}^2', '\\RR '), ('?{\\cal A}_0', '\\Aq ')]
def dn(n, after, start, end, *more): return o(n, after, start, end, *more, *UU)
HF = 'For example, the general solution for the null string case'
RULES['hep-th/9909092'] = gen('B') + [
  ('hx', '\\label{hem}', '= ', ' , \\\\', [('\\mu^0', '\\lz '), ('g^{\\nu\\lambda}(x)p_{\\lambda}', '\\gI_{NL}\\Pm_{L}'), ('#ein', 'N1')]), *[('hp' + str(q), '\\label{hem}', ', \\\\ \\nl', ' = 0', [('\\pu p_{\\rho}-\\pk (\\mu^k p_{\\rho})', '\\Dd_{K}'), ('\\mu^0', '\\lz '), ('\\p_{\\rho}g^{\\nu\\lambda}(x)p_{\\nu}p_{\\lambda}', '\\dI_{KNL}\\Pm_{N}\\Pm_{L}'), ('#ein', v)]) for q, v in enumerate(('K0', 'K1'))],
  ('fx', HF, '&=&', ' ,\\\\', [('g^\\nu(v)', '\\gv '), ('\\int\\limits_{}^{\\s^{1}} \\frac{\\mu^0(s)}{[\\mu^{1}(s)]^2}ds', '\\Is '), ('f^\\nu(v)', '\\fv ')]), ('fp', HF, 'p_\\nu(\\tau,\\s^{1})&=&', ' ,\\ea', [('f_\\nu(v)', '\\fv '), ('\\mu^{1}(\\s^{1})', '\\lo ')]),
  dn('ng00', DN, 'g_{00}&=&', ' \\h,\\h'), dn('ng11', DN, 'g_{11}=', ', \\\\ \\label{dnm}'), dn('ng22', DN, 'g_{22}&=&', ',\\\\'), dn('ng33', DN, 'g_{33}&=&', ' , \\\\'), dn('ng03', DN, 'g_{03}&=&', ', \\ea'), ('neU', DN, '\\exp(\\pm 2U) = \\Biggl[', '\\Biggr]', []), ('nRR', DN, '{\\cal R}^2 =', ' , \\ea', []),
  o('Hq', '\\label{s032}', '{\\cal H} = \\int\\Bigl(', '\\Bigr)', ('dg_{00}', '\\dzz '), ('dg_{03}', '\\dzt '), ('dg_{33}', '\\dtt ')), o('h', 'reads: \\ba\\nl \\exp({\\cal H})', 'h=', '. \\ea'), o('u0a', '\\ba\\nl \\dot t(\\tau)=', '=', ' , \\\\', ('\\exp(-{\\cal H})', '\\frac{1}{h}')), o('u3a', '\\label{s032}', '\\dot\\varphi (\\tau)=', ' , \\\\', ('\\exp(-{\\cal H})', '\\frac{1}{h}')),
  o('r2a', 'expressed by the equalities: \\ba\\nl', '\\dot r^2&=&', ' ,\\hspace'), o('G', 'expressed by the equalities: \\ba\\nl', 'G =', ', \\\\'), o('t2', '\\label{t.2}', '\\int\\limits^{\\theta}d\\theta', ' . \\ea', ('g_{22}G\\frac{\\p h}{\\p\\theta}', '\\Gg \\dh '), ('h\\frac{\\p g_{22}G}{\\p\\theta}', 'h \\dGg ')),
  dn('gx', 'where \\ba\\nl t-t_0&=&', '\\int\\limits_{r_0}^{r}dr', ' , \\\\ \\label{GSC}'), dn('gp', '\\label{GSC}', '&=&\\mp', ' , \\\\', ('\\int\\limits', '-\\int\\limits')), o('gc', '\\label{GSC}', '\\int\\limits_{r_0}^{r}drW', ' ,\\\\', ('^{-1/2}', 'W^{-1/2}')), dn('gW', '\\label{GSC}', 'W&=&', ', \\\\ \\nl {\\cal A}_0'), dn('gA', '\\label{GSC}', '{\\cal A}_0&=&', ',\\h')]
# ---------------------------------------------------------------- hep-th/9911210: x^q, x^s, x^alpha, x^i
QS = [('~g^0_{%s}' % i, '\\g%s ' % j) for i, j in (('qq', 'qq'), ('qs', 'qs'), ('ss', 'ss'), ('rr', 'rr'))] + [('~g_{%s}' % i, '\\g%s ' % j) for i, j in (('qq', 'qq'), ('qs', 'qs'), ('ss', 'ss'))] + [('~g_{rr}^0', '\\grr '), ('~g_{rr}', '\\grr '), ('~g^0_{kk}', '\\gkk '), ('~g_{kk}', '\\gkk '), ('~C^q', '\\Ca '), ('~C^s', '\\Cb '), ('?h^0', 'h '), ('?G^0', 'G '), ('?V^0', 'V '), ('?\\mp', '-'), ('?\\pm', '+'), ('?\\int_{y^r_0}^{y^r}du\\frac', '\\frac'), ('?\\int_{y^r_0}^{y^r}du', ''), ('?\\int_{y^r_0}^{y^r}\\frac{du}', '\\frac{1}'),
      ('?W^{1/2}_0', '\\sqrt{\\Wq }'), ('?U^{1/2}_0', '\\sqrt{\\Wq }'), ('?\\exp(-{\\cal H})', '\\frac{1}{h}'), ('?C^0_k', '\\Ck '), ('?D^0_k', '\\Ck '), ('?C_k', '\\Ck '), ('?\\lambda^0', '\\lz '), ('?T_1', 'T ')]
def q(n, after, start, end, *more): return (n, after, start, end, BIG + flat(list(more)) + QS + NL)
BR = '{\\left( \\mathcal{E}'; X2, X3 = '\\label{exsdv}', '= constants,\\ea where for'
SB = [('?r^d', 'r^{\\dd }'), ('?u^d', 'u^{\\dd }'), ('?\\tilde{d}', '\\dt '), ('?k_{\\dt }', 'k '), ('?+d}', '+\\dd }'), ('?{d+', '{\\dd +'), ('?-\\frac{d}', '-\\frac{\\dd }'), ('?\\mathcal{E}', '\\Ec '), ('?\\mathcal{CE}', '\\Cc \\Ec '), ('?\\mathcal{C}', '\\Cc '), ('?\\left(C^{D-1}\\right)', '\\Cn '), ('?C^{D-1}', '\\Cn '), ('?\\left(C^{9}\\right)', '\\Cn '), ('?C^9', '\\Cn '), ('?E^{\\mu}', '\\Em '), ('?k_6', 'k '), ('?\\int_{r_0}^{r}du', ''), ('?\\int_{r_0}^{r}\\frac{du}', '\\frac{1}'), ('?r_{0}', 'r_0'), ('?\\ln', '\\log'), ('?\\mbox{\\scriptsize{2}}F_{1}', '{}_2F_1'), ('?\\mp', '-'), ('?\\pm', '+')]
def b(n, after, start, end, *more): return (n, after, start, end, BIG + flat(list(more)) + SB + NL)
TT = '\\label{expls}'
RULES['hep-th/9911210'] = gen('C') + [
  q('cs', '\\label{c2}', '\\label{c2}', ' = 0', ('\\dot y^q', '\\ya '), ('\\dot y^s', '\\yb ')), q('yq', 'compatible with (\\ref{c2})', '\\dot y^q(\\tau) =', ' , \\\\'), q('ys', '\\label{sqs}', '\\dot y^s(\\tau)=', ' , \\\\'), q('Hq', '\\label{sqs}', '\\int\\Bigl(', '\\Bigr)', *[('~g^{%s}dg_{%s}' % (i, i), '\\h%s \\d%s ' % (i, i)) for i in ('qq', 'qs', 'ss')]),
  q('G', '\\label{c1a}', 'G =', E), q('ein', '\\label{eyi}', '\\frac{1}{2}', ' = 0', ('g^{ij}\\left[\\p_j \\left(C^2 \\frac{G}{h}\\right) - \\left(\\p_j g_{\\alpha\\beta}\\right) \\dot y^{\\alpha}\\dot y^{\\beta}\\right]', '\\frac{1}{2}\\gii (\\dU -\\dA )')),
  q('eif', '\\label{eyif}', '\\label{eyif}', ' = 0', ('\\frac{d}{d\\tau}\\left(g_{ii}\\dot{y}^{i}\\right)^2', '\\dhh '), ('\\p_i\\left[g_{ii}\\left(C^2\\frac{G}{h} +V\\right)\\right]', '\\dhV '), ('\\sum_{j\\ne i}', ''), ('\\p_i \\left(\\frac{g_{ii}}{g_{jj}}\\right)', '\\dgk '), ('\\left(g_{jj}\\dot{y}^{j}\\right)^2', '(\\gjj \\yb )^2'), ('\\dot{y}^{i}', '\\ya ')),
  q('fk', '\\label{fik}', '&=& C_k', '\\\\ \\nl &=& E_k', (' \\left(y^r,...,y^{k-1},y^{k+1},...\\right)', '\\Ck ')), q('fr', '\\label{fid}', '&=&', '\\\\ \\nl &=& E_r', ('\\sum_{k}-1', '2-1'), ('\\sum_{k}\\frac{C_k}{g_{kk}}', '\\Sk '), ('\\left\\{', '['), ('\\right\\}', ']')),
  q('xq', 'where $y^k$ are constants and', 'y^q = y^q_0', ',\\h'), q('xs', 'where $y^k$ are constants and', 'y^s = y^s_0', ',\\h'), q('xt', '\\label{exs}', '\\tau = \\tau_{0}', ' ,\\h'), q('xW', '\\label{exs}', 'W_0 =', ' , \\h'), q('xC', '\\label{exs}', 'C^0_{k} =', E),
  q('zq', 'one obtains \\ba\\nl y^q', '= y^q_0', ', \\\\'), q('zs', '\\label{exsl}', 'y^s = y^s_0', ' \\\\'), q('zt', '\\label{exsl}', '\\tau = \\tau_{0}', E),
  q('tq', 'The corresponding solutions for $y^M$', 'y^q_0', ', \\\\'), q('ts', 'The corresponding solutions for $y^M$', 'y^s_0', ', \\\\', ('\\mp2', '-2')), q('tU', 'The corresponding solutions for $y^M$', 'U_0 &=&', ' , \\h'), q('tD', 'The corresponding solutions for $y^M$', 'D^0_{k} =', E, ('\\left\\{', '('), ('\\right\\}', ')')),
  b('eA', 'solitonic $(\\tilde{d}-1)$-brane', '\\exp\\left(2A\\right) =', ', \\h'), b('eB', 'solitonic $(\\tilde{d}-1)$-brane', '\\exp\\left(2B\\right) = \\left(', ', \\h k', ('1+', '\\left(1+')),
  b('dm', 'The result is \\ba\\nl', 'y^{\\mu}_0', ',\\h r'), b('dp', X2, '\\varphi_0', ',\\h'), b('dt', X2, '\\tau_0', ';\\h'), b('Cc', X3, '\\mathcal{C} =', ' > 0'), b('em', X3, 'y^{\\mu}_0', ', \\\\ \\nl \\varphi'), b('ep', X3, '\\varphi_0', ', \\\\ \\label{expls}'),
  b('t1', TT, '\\tau_0 ', 'F_2\\left('), b('t2', TT, '\\nl ', '\\\\ \\nl \\pm', ('F_1\\left(1/4,1/2,-3/4;5/4;-\\frac{r_0^2}{\\mathcal{C}}, -\\frac{r_0^2}{k_6}\\right)', '\\Ff ')), b('t3', TT, '\\right)\\\\ \\nl \\pm', '\\\\ \\nl \\mp'), b('t4', TT, '\\\\ \\nl \\mp \\frac{\\Gamma', '. \\ea', ('(1/4)k_6', '-\\frac{\\Gamma(1/4)k_6'), ('\\left(1 - \\frac{k_6}{\\mathcal{C}} \\right)^{-1/4}\\mbox{\\scriptsize{2}}F_{1}\\left(1/4,3/2;3/4;\\left(1 - \\frac{k_6}{\\mathcal{C}}\\right)^{-1}\\right)', '\\Hr '))]
# ---------------------------------------------------------------- hep-th/0108162: the reduced equations have the names of rules/probe_strings.py, for T = 0 (prefix n) and for the string (prefix s)
IX = ['\\mu', '\\nu', '\\lambda', 'M', 'N', 'K', 'L', 'a', 'b', 'c']
RD = BIG + [('?\\left.\\right.', '')] + [x for i in IX for x in (('~\\left(\\p_0-\\lambda^1\\p_1\\right)^2 X^' + i, '\\Dq_{%s}' % i), ('~\\left(\\p_0-\\lambda^1\\p_1\\right) X^' + i, '\\Dx_{%s}' % i), ('~\\p_1^2X^' + i, '\\Xq_{%s}' % i), ('~\\p_1X^' + i, '\\Xs_{%s}' % i), ('~C^{%s}_{\\pm}' % i, '\\Cp_{%s}' % i), ('~A^{\\pm}_{%s}' % i, '\\Am_{%s}' % i), ('~A_{%s}' % i, '\\Am_{%s}' % i),
      ('~\\ddot{y}^' + i, '\\Yq_{%s}' % i), ('~\\dot{y}^{%s}' % i, '\\Yd_{%s}' % i), ('~\\dot{y}^' + i, '\\Yd_{%s}' % i))] + [('~\\Gamma_{%s,%s}' % (i, j), '\\Gl_{%s%s}' % (i, k)) for i in 'aLK' for j, k in (('MN', 'MN'), ('\\mu N', '\\mu N'))] + [('~\\Gamma^{K}_{MN}', '\\Gu_{KMN}'), ('?g_{\\mu a}', 'g_{\\mu a}'), ('?(y^a)', ''), ('?\\left(X\\right)', ''), ('?k^{\\mu\\nu}', '\\gi_{\\mu\\nu}'), ('?k_0^{\\mu\\nu}', '\\gi_{\\mu\\nu}'), ('?\\pm', '+'), ('?\\mp', '-')] + NL
def d(n, after, start, end, *more, v=''): return (n, after, start, end, flat(list(more)) + RD + [('#ein', v)])
def di(n, vals, *a): return [d(n + '_' + v.replace('=', ''), *a, v=v) for v in vals.split()]
SOL = [('?g^0_{\\nu A}', 'g_{\\nu 1}'), ('?-\\frac{h^0_{AA}}{V^{0}}', '-\\frac{h_{11}}{\\Vv }'), ('?-\\frac{h^0_{AA}}{V^{\\pm 0}}', '-\\frac{h_{11}}{\\Vv }')]
HY = [('\\frac{d}{d\\tau}\\left(h_{ab}\\dot{y}^b\\right)', '\\dhy '), ('\\left(\\p_a h_{bc}\\right)', '\\dh_{abc}')]
N1, N2, S3, SG = 'one obtains the conserved quantities :', 'these equalities can be rewritten as', '\\section{\\bf Exact solutions for the tensile 1-brane}', 'one reduces the problem to solving the equations'
H3 = ('h_{ab}\\equiv', ',\\h V')
AB = [('?A_1^{\\pm}', '\\Aa '), ('?A_2^{\\pm}', '\\Ab '), ('?A_3^{\\pm}', '\\Ac '), ('?\\sum_{k=0}^{\\infty}', ''), ('?k!', '\\kf '), ('?\\mathcal{P}', '\\Pq '), ('?\\mathcal{Q}', '\\Pq '), ('?q_\\mu', '\\qm '), ('?\\mbox{}_2F_1', '{}_2F_1')] + NL
def ka(n, after, start, end): return (n, after, start, end, flat(AB))
KK, KR = 'Without using the Kasner constraints', '{\\it Kerr space-time} with metric taken in the form'
KS = [('?A_0^\\pm', '\\Aa '), ('?A_3^\\pm', '\\Ac '), ('?A_0^2', '\\Aa^2'), ('?A_3^2', '\\Ac^2'), ('?A_0 A_3', '\\Aa \\Ac '), ('?C^0_\\pm', '\\Ca '), ('?C^3_\\pm', '\\Cb '), ('?\\lambda^0', '\\lz '), ('?D_2\\left(r;T\\right)', '\\Dw '), ('?\\int_{r_0}^{r}dr', ''), ('?\\rho^2_0', '\\rho_0^2'), ('~{\\left[-\\Delta^3\\Dw\\right]^{-1/2}', '')]
def ke(n, after, start, end, *more): return (n, after, start, end, BIG + flat(list(more)) + flat(KS) + OR + MET)
RULES['hep-th/0108162'] = gen('D') + ghosts('D') + [
  *di('nfi', 'mu0 mu3 mu4', N1, '\\ba\\nl', '= A_{\\mu}'), *di('nle', 'a1 a2', N1, 'are reduced to \\ba\\nl', ' = 0\\\\'), *di('nemal', 'a1 a2', N2, '\\ba\\nl', ' = 4', *HY, ('\\p_a V', '\\dU_{a}')), *di('nemar', 'a1 a2', N2, '\\p_a V = ', '\\\\', ('4\\p_{[a}A_{b]}', '2(\\dAe_{ab}-\\dAe_{ba})')), d('nc2a', '\\label{c2a}', '\\label{c2a}', ' =0', ('V', '\\Vv ')), *di('nh', 'a1b1 a1b2 a2b2', '\\label{c2a}', *H3), d('nV', '\\label{c2a}', 'V\\equiv', ' \\h A_{a}'),
  d('kk', 'type notations and', 'dy^N =', E, ('dy^a', '\\Yd_{a}'), ('dy^b', '\\Yd_{b}'), ('dy^\\mu', '\\Yd_{\\mu}'), ('dy^\\nu', '\\Yd_{\\nu}'), ('A^\\mu_a', '\\Kk_{\\mu a}'), ('A^\\nu_b', '\\Kk_{\\nu b}')),
  ('emat_a1', '\\label{emat}', '\\label{emat}', ' = 0', flat([('\\frac{d}{d\\tau}\\left(h_{aa}\\dot{y}^a\\right)^2', '\\dhh '), ('\\p_a\\left(h_{aa} V\\right)', '\\dhV '), ('\\sum_{b\\ne a}', ''), ('\\p_a\\left(\\frac{h_{aa}}{h_{bb}}\\right)', '\\dgk '), ('4\\p_{[a}A_{b]}', '\\cu '), ('\\dot{y}^a', '\\ya '), ('\\dot{y}^b', '\\yb ')]) + NL),
  ('fa', 'compatible with (\\ref{c2a}) and (\\ref{mc})', '^2 = ', '=E_{\\alpha}', flat([('D_{\\alpha} \\left(y^a\\ne y^{\\alpha}\\right)', '\\Dk '), ('h_{\\alpha\\alpha}', '\\hk '), ('\\left( A_{r}-\\p_r f\\right)\\dot{y}^r', '\\ar \\yr ')])), ('fr', '\\label{fia}', '^2 = ', '= E_r', flat([('h_{rr}\\left\\{\\left(\\sum_{\\alpha}-1\\right) V - \\sum_{\\alpha}\\frac{D_{\\alpha}}{h_{\\alpha\\alpha}}\\right\\}', '\\hr ((2-1)V-\\Sk )'), ('\\sum_{\\alpha}\\left(A_{r}-\\p_r f\\right)', '2\\ar ')])),
  *di('nX', 'mu0 mu3 mu4', 'for a null $p$-brane in the considered', '\\int_{X_0^A}^{X^A}', 'd u', *SOL), d('ntau', 'for a null $p$-brane in the considered', '\\pm \\int_{X_0^A}^{X^A}', 'd u', *SOL),
  ('sgam', S3, '\\lambda^1&', '\\end{array}', flat([('\\lambda^1', '\\la_1'), ('\\lambda^0', '\\lz ')])), d('sL', S3, 'and obtain \\ba\\nl &&{\\cal L}=', '.\\ea'), *di('sell', 'L0 L1', 'following from this Lagrangian density are', '\\ba\\nl', '= \\left(2'), *di('selr', 'K0 K3 K4 K1 K2', 'following from this Lagrangian density are', '&&= ', ',\\\\'),
  d('sc1l', 'following from this Lagrangian density are', '\\right),\\\\ \\nl', ' = 0,\\\\'), d('sc2', 'following from this Lagrangian density are', '= 0,\\\\ \\nl', '=0. \\ea'), *di('sle', 'K0 K1', 'Applying this ansatz', 'one obtains \\ba\\nl', ' = 0'), d('st1', 'Applying this ansatz', '= 0.\\ea \\ba\\nl', ' = 0,\\\\'), d('st2', 'Applying this ansatz', '= 0,\\\\ \\nl', ' = 0'),
  *di('sfi', 'mu0 mu3 mu4', 'conserved quantities \\cite{0103154}', '\\ba\\nl', '= A^'), *di('semal', 'a1 a2', SG, '\\ba\\nl', ' = 4', *HY, ('\\p_a V^\\pm', '\\dU_{a}')), *di('semar', 'a1 a2', SG, '\\p_a V^\\pm = ', '\\\\', ('4\\p_{[a}A^\\pm_{b]}', '2(\\dAe_{ab}-\\dAe_{ba})')), d('sc2a', SG, '\\dot{y}^b\\\\ \\nl', ' =0', ('V^\\pm', '\\Vv ')), d('sV', SG, 'V^{\\pm}\\equiv', ',\\h'),
  *di('sX', 'mu0 mu3 mu4', 'under the same conditions on the metric', '\\int_{X_0^A}^{X^A}', 'd u', *SOL), d('stau', 'under the same conditions on the metric', '\\pm \\int_{X_0^A}^{X^A}', 'd u', *SOL),
  ka('Sr1', KK, 'constant ', ',\\\\'), ka('Sp1', KK, '\\mathcal{P}\\equiv', ' ,\\h'), ka('Sr2', 'for $q_1 > q_2$', 'constant ', ',\\\\'), ka('Sp2', 'for $q_1 > q_2$', '\\mathcal{Q}\\equiv', ',\\h'),
  *[ke(n, KR, s, e) for n, s, e in (('kg00', 'g_{00}&=&', ',\\h'), ('kg11', 'g_{11}=', ',\\h'), ('kg22', 'g_{22}=', ', \\\\'), ('kg33', 'g_{33}&=&', ' ,\\h'), ('kg03', 'g_{03}=', ' , \\ea'), ('krh', '\\rho^2=', ' \\h,\\h'), ('kDe', '\\Delta=', ' , \\ea'))],
  ke('jx', KR, 'I^{0}_{\\pm}\\left(r;T\\right)=', ',\\\\'), ke('jp', KR, 'I^{3}_{\\pm}\\left(r;T\\right)=', ',\\\\'), ke('jt', KR, 'I_{0}^{\\pm}\\left(r;T\\right)=', ',\\h'), ke('jD', KR, 'D_2\\left(r;T\\right)=', '.\\ea'), ke('E1', 'find the orbit', 'E_1(r)=', ',\\\\'), ke('E2', 'find the orbit', 'E_2(\\theta)=', ',\\h')]
