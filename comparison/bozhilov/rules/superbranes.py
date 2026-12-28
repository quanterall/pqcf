"""Rules for hep-th/9806134, hep-th/9901160, hep-th/9901153 and hep-th/9711136: tensionless (super)branes, written with single spaces (FLAT). The variables stand for elements of the Grassmann
algebra of superalg.erl, so the order of the factors is kept. Index sums (einstein.py): j, i = 1, 2 along the brane; alpha = 0..f (spinor), beta = 0..v (two spinors, for N = 2); A, B, C = 1, 2, 3 of SO(8); P, Q = 0, 1, 2 for J, K. The superscript A
and the sum over the supersymmetries are dropped: a variable with a contracted spinor index contains this sum. Brackets with delta: \\ta, \\tb = the terms at sigma_1, sigma_2 after partial integration."""
import re
FLAT = True
def flat(x): return [x] if isinstance(x, tuple) else [z for y in x for z in flat(y)]
BIG = [('?\\%s%s' % (b, s), s) for b in ('biggl', 'biggr', 'Biggl', 'Biggr', 'bigl', 'bigr', 'Bigl', 'Bigr') for s in (' ', '')]
NL = [('?- \\\\ \\nl &-&', '-'), ('?-\\\\ \\nl &-&', '-'), ('?+ \\\\ \\nl &+&', '+'), ('?\\\\ \\nl &+&', '+'), ('?\\\\ \\nl &-&', '-'), ('?\\\\ \\nl', ''), ('?\\nl', ''), ('?&&', ''), ('?&+&', '+'), ('?&-&', '-'), ('?\\\\', '')]
SU = [('?\\sum_A', ''), ('?\\sum_B', ''), ('?\\delta^{AB}', '')] + [('?' + a, b) for x in 'AB' for a, b in [('^{%s\\%s}' % (x, g), '^\\%s' % g) for g in ('alpha', 'beta')] + [('^{%s%s}' % (x, g), '^' + g) for g in 'abcd'] + [('^%s_%s' % (x, g), '_' + g) for g in 'abcd'] + [('^%s_\\%s' % (x, g), '_\\' + g) for g in ('alpha', 'beta')] + [('^%s_{\\%s}' % (x, g), '_{\\%s}' % g) for g in ('alpha', 'beta')] + [('(p_{\\theta\\alpha}^A', '(p_{\\theta\\alpha}'), ('p_{\\theta\\alpha}^A', 'p_{\\theta\\alpha}'), ('_\\alpha^{A gh}', '_\\alpha^{gh}'), ('^A_{\\theta\\alpha}', '_{\\theta\\alpha}'), ('\\theta^A', '\\theta'), ('\\kappa^A', '\\kappa'), ('\\mu^A', '\\mu'), ('\\zeta^A', '\\zeta')]]
def f(n, after, start, end, *more, v=None): return (n, after, start, end, BIG + NL + SU + flat(list(more)) + ([('#ein', v)] if v is not None else []))
S1, S2 = ['(\\ul \\sigma_1)', '(\\us_1)', '(\\ul{\\sigma_1})'], ['(\\ul \\sigma_2)', '(\\us_2)', '(\\ul{\\sigma_2})']
def two(a, b): return [('?' + a + s, '\\ta ') for s in S1] + [('?' + b + s, '\\tb ') for s in S2]
# ---------------------------------------------------------------- the constraints
def bracket(n, after, start, a, b, end=']'): return f(n, after, start, end, two(a, b))
CO = [('?C^{%s%s}' % (x, y), '\\Cx_{%s%s}' % (x, y)) for x in 'abcd' for y in 'abcd'] + [('?\\hat I^{%s%s}' % (x, y), '\\Io_{%s%s}' % (x, y)) for x in 'abcd' for y in 'abcd'] + [('?I^{%s%s}' % (x, y), '\\Io_{%s%s}' % (x, y)) for x in 'abcd' for y in 'abcd'] + [('?I^{-+}', '\\Ir ')] + \
     [(('?' + h + 'I^{%s%s}') % (s, x), '\\I%s_{%s}' % (q, x)) for h in ('\\hat ', '') for s, q in (('+', 'p'), ('-', 'm')) for x in 'abc']
PM = lambda s: [('?^{\\pm ', '^{' + s), ('?\\pm', s)]
def ham(p):
    H, A1 = '\\hat I', 'satisfy the following (equal $\\tau$) Poisson bracket algebra'
    N2, IA, HA = 'non-zero Poisson brackets', 'obey the following Poisson bracket algebra', 'Their algebra reads (only the non-zero Poisson brackets are written):'
    DD = {'0': ('\\{T_{j}(\\ul \\sigma_1),D_{\\alpha}', '\\{D_{\\alpha}(\\ul \\sigma_1),D_{\\beta}(\\ul \\sigma_2)\\}&=& ', 'T_{\\beta}(\\ul \\sigma_2)\\}&=& '), 'A': ('\\{T_{j}(\\ul \\sigma_1),D^A_{\\alpha}', '\\{D^A_{\\alpha}(\\ul \\sigma_1),D^B_{\\beta}(\\ul \\sigma_2)\\}&=& ', 'T^B_{\\beta}(\\ul \\sigma_2)\\}&=& ')}[p]
    pp = [('p^+', '\\pp ')]; sab = [('?v^%s\\sigma^{ab}p_v^%s' % (s, s), '\\vs%s ' % q) for s, q in (('+', 'p'), ('-', 'm'))]
    A = {'0': '', 'A': 'A'}[p]; rv = '\\label{rev}'
    TH = [('?(\\s^a v^+)^\\alpha D_a', '\\sD '), ('?(\\not p \\s^+ \\s^a v^-)^\\alpha \\hat G_a', '\\sG '), ('?(\\not p \\s^+ \\s^a v^-)^\\alpha \\Psi_a', '\\sP '), ('?D^\\alpha', '\\Da '), ('p^+', '\\pp ')]
    def ia(n, after, s, e, *m): return f(n, after, s, e, *m, CO)
    def hats(n, s, e, *m): return ia(n, HA, s, e, *m)
    out = [f('D', {'0': 'given by the expressions:', 'A': '\\label{D}'}[p], {'0': 'D_{\\alpha}&=& ', 'A': 'D_\\alpha^A='}[p], '. \\ea', ('p_{\\theta\\alpha}', '\\pt '), ('?(\\not{p}\\theta)_{\\alpha}', '\\pst '), ('?(\\not{p}\\theta)_\\alpha', '\\pst ')),
           f('Tj', {'0': 'given by the expressions:', 'A': '\\label{T0,Tj}'}[p], {'0': 'T_j &=& ', 'A': 'T_j='}[p], {'0': ', \\h', 'A': '. \\ea'}[p], ('p_\\nu\\p_j x^\\nu' if p == 'A' else 'p_{\\nu}\\p_j x^{\\nu}', '\\px '), ('?p_{\\theta\\alpha}\\p_j\\theta^\\alpha', '\\pth '), ('?p_{\\theta\\alpha}\\p_j \\theta^{\\alpha}', '\\pth ')),
           bracket('b0j', A1, 'T_{j}(\\ul \\sigma_2)\\}&=& [', 'T_0', 'T_0'), bracket('bjk', A1, 'T_{k}(\\ul \\sigma_2)\\}&=& [', '\\delta_{j}^{l}T_{k}', '\\delta_{k}^{l}T_{j}'),
           bracket('bjD', DD[0], '&=& ', 'D_{\\alpha}', '', ' \\p_j'), f('bDD', A1, DD[1], ' \\delta^p', ('\\not{p}_{\\alpha\\beta}', '\\pkl ')),
           bracket('bjT', N2, '[', 'T_{\\alpha}', 'T_{\\alpha}'), f('bTT', N2, DD[2], ' \\delta^p', ('\\not{p}_{\\alpha\\beta}', '\\pkl '), ('T_0', '\\Tz ')),
           f('dep', 'functionally dependent:', '\\nl ', '= 0', ('?(\\not p T)^{\\alpha}', '\\psT '), ('?(\\not p T^A)^{\\alpha}', '\\psT '), ('?D^{\\alpha}', '\\Da '), ('?D^\\alpha', '\\Da '), ('T_0', '\\Tz ')),
           f('Iab', 'generate these transformations', 'I^{ab}&=&', ', \\h', ('u_{\\nu}^a p^{b\\nu}_u', '\\uab '), ('u_{\\nu}^b p^{a\\nu}_u', '\\uba '), sab), f('Ir', '\\label{ncon}', 'I^{-+}&=&', ', \\\\', ('v_{\\alpha}^+ p_v^{+\\alpha}', '\\vsp '), ('v_{\\alpha}^- p_v^{-\\alpha}', '\\vsm ')),
           *[f('I' + q, '\\label{ncon}', 'I^{\\pm a}&=&', ' , \\h', ('u_{\\mu}^\\pm p_u^{a\\mu}', '\\uab '), ('v^\\mp \\sigma^\\pm \\sigma^a p_v^\\mp', '\\vsp ')) for q in 'pm'],
           ia('aII', IA, '\\{I^{ab},I^{cd}\\}&=&', ', \\\\'), *[ia('aRI' + q, IA, '\\{I^{-+},I^{\\pm a}\\}&=&', ', \\\\', PM(s)) for s, q in ('+p', '-m')], *[ia('aII' + q, IA, '\\{I^{ab},I^{\\pm c}\\}&=&', ', \\\\', PM(s)) for s, q in ('+p', '-m')], ia('aPM', IA, '\\{I^{+a},I^{-b}\\}&=&', ' . \\ea'),
           f('rev', rv, '&=&', ', \\h', ('(\\sigma^a v^+)^\\alpha D_a', '\\sD '), ('(\\not p \\sigma^+ \\sigma^a v^-)^\\alpha G_a', '\\sG '), pp), f('Ga', rv, 'G^{Aa} = ' if A else 'G^a = ', '. \\ea', ('(v^- \\sigma^a \\sigma^+)_\\beta D^\\beta', '\\vD ')),
           f('bDa', 'second class ones:', '\\}&=&', '\\delta^p(', ('C^{ab}', '\\Cx_{ab}'), pp, ('T_0', '\\Tz ')), f('bGa', 'second class ones:', 'G^{Bb}(\\us_2)\\}&=&' if A else 'G^b(\\us_2)\\}&=&', '\\da', ('C^{ab}', '\\Cx_{ab}'), pp), f('Gh', 'hat G^{Aa} = ' if A else '\\hat G^a = ', 'G^{Aa} + ' if A else 'G^a + ', ' \\h', pp, ('\\Psi^a', '\\Ps ')),
           f('Th1', '\\hat T^\\alpha &=&' if not A else '\\hat T^{A\\alpha} &=&', '&=&', ' \\\\ \\nl', TH), f('Th2', '\\hat T^\\alpha &=&' if not A else '\\hat T^{A\\alpha} &=&', '\\nl &=&', '. \\ea', TH),
           f('Tjh', 'change as follows', '\\hat T_j &=& ', ' , \\\\', ('T_j', '\\Tj '), ('C^{ab}\\Psi_a \\p_j \\Psi_b', '\\psp ')), f('jab', 'change as follows', 'j^{ab}=', ', \\\\', ('?(v^-\\s_c\\s^{ab}\\s^+\\s_d v^-) \\Psi^c\\Psi^d', '\\jj '), ('?(v^-\\s_c\\s^{ab}\\s^+\\s_d v^-)\\Psi^c\\Psi^d', '\\jj ')), f('jma', 'change as follows', 'j^{-a}=', ' . \\ea', pp, ('j^{ab}p_b', '\\jp ')),
           bracket('h0j', HA, '\\{T_0(\\us_1),\\hat T_j(\\us_2)\\}&=&\\bigl (', 'T_0', 'T_0', '\\bigr )'), bracket('hjk', HA, '\\hat T_k(\\us_2)\\}&=& \\bigl (', '\\delta_j^l \\hat T_k', '\\delta_k^l \\hat T_j', '\\bigr )'), bracket('hjT', HA, ('\\hat T^A_\\alpha' if A else '\\hat T_\\alpha') + '(\\us_2)\\}&=& \\bigl (', '\\hat T_\\alpha', '\\hat T_\\alpha', '\\bigr )'),
           f('hTT', HA, ('\\hat T^B_\\beta' if A else '\\hat T_\\beta') + '(\\us_2)\\}&=& ', '\\da', ('\\s^+_{\\alpha\\beta}', '\\spkl '), ('T_0', '\\Tz ')), f('hRT', HA, '\\{I^{-+},\\hat T^A_\\alpha \\}&=&' if A else '\\{I^{-+},\\hat T_\\alpha \\}&=&', ' , \\h', ('\\hat T_\\alpha', '\\Tk ')),
           f('hmT', HA, '\\{\\hat I^{-a},\\hat T^A_\\alpha \\}=' if A else '\\{\\hat I^{-a},\\hat T_\\alpha \\}=', ' , \\\\', pp, ('p^a\\hat T_\\alpha', '\\pTk '), ('(\\s^+ \\s^{ab}v^-)_\\alpha\\Psi_b T_0', '\\sPT ')),
           hats('hII', '\\{\\hat I^{ab},\\hat I^{cd}\\}&=&', ' , \\\\'), hats('hRp', '\\{I^{-+},I^{+a}\\}&=&', ' , \\h'), hats('hRm', '\\{I^{-+},\\hat I^{-a}\\}=', ' , \\\\'), hats('hIp', '\\{\\hat I^{ab},I^{+c}\\}&=&', ' , \\h'), hats('hIm', '\\{\\hat I^{ab},\\hat I^{-c}\\}=', ' , \\\\'), hats('hpm', '\\{I^{+a},\\hat I^{-b}\\}&=&', ' , \\\\'),
           f('hmm', HA, '\\{\\hat I^{-a},\\hat I^{-b}\\}&=&', ' . \\ea', ('\\int d^p\\s', ''), pp, ('j^{ab}', '\\jo '), ('T_0', '\\Tz '))]
    # -------------------------------------------------------- the BRST charge
    P, E3 = '{\\cal P}', 'abc'
    U = {'a': 'A', 'b': 'B', 'c': 'C'}
    LO = [('?d^p\\s', ''), ('?\\int', ''), ('?\\{', '['), ('?\\}', ']'), ('?\\hat T_j', '\\Tj_{j}'), ('?\\hat T_\\alpha', '\\Th_{\\alpha}'), ('?T_0', '\\Tz '),
          ('?\\eta^j\\p_j\\eta^\\alpha', '\\eh_{j}\\dA_{\\alpha j}'), ('?\\eta^\\alpha\\s^+_{\\alpha\\beta}\\eta^\\beta', '\\ese '), ('?\\s^+_{\\alpha\\beta}\\eta^\\beta', '\\se_{\\alpha}'),
          ('?(\\p_j%s_0 )' % P, '\\dPz_{j}'), ('?(\\p_j%s_0)' % P, '\\dPz_{j}'), ('?(\\p_j%s )' % P, '\\dPz_{j}'), ('?(\\p_k%s_j )' % P, '\\dP_{ji}'), ('?(\\p_j%s_\\alpha )' % P, '\\dPA_{\\alpha j}'), ('?%s_k\\p_j\\eta^k' % P, '\\Ph_{i}\\dE_{ij}'), ('?%s_k(\\p_j\\eta^k)' % P, '\\Ph_{i}\\dE_{ij}'), ('?%s_k' % P, '\\Ph_{i}'), ('?%s_j' % P, '\\Ph_{j}'), ('?%s_0' % P, '\\Pz '), ('?%s_\\alpha' % P, '\\PA_{\\alpha}'),
          ('?\\p_j\\eta^\\alpha', '\\dA_{\\alpha j}'), ('?\\p_j\\eta^j', '\\dv '), ('?\\p_k\\eta^k', '\\dv '), ('?\\p_j\\eta^0', '\\dez_{j}'), ('?\\eta^0', '\\ez '), ('?\\eta^j', '\\eh_{j}'), ('?\\eta^k', '\\eh_{i}'), ('?\\eta^\\alpha', '\\eA_{\\alpha}'),
          ('?(\\s^+\\s^{ab}v^-)_\\alpha\\Psi_b', '\\Xs_{\\alpha A}'), ('?p^+', '\\pp '), ('?p^a', '\\pau_{A}'), ('?\\Psi_b', '')]
    GL = [('?\\hat I^{ab}', '\\Io_{AB}'), ('?\\eta_{ab}', '\\eo_{AB}'), ('?I^{-+}', '\\Ir '), ('?\\eta_{-+}', '\\er '), ('?\\hat I^{-a}', '\\Im_{A}'), ('?I^{+a}', '\\Ip_{A}'), ('?%s^{-+}' % P, '\\Pr ')] + [('?j^{ab}', '\\jo_{AB}')] + \
         [('?%s^{%s%s}' % (P, x, y), '\\Po_{%s%s}' % (U[x], U[y])) for x in E3 for y in E3] + [('?\\eta^{%s.}_{.%s}' % (x, y), '\\eo_{%s%s}' % (U[x], U[y])) for x in E3 for y in E3] + \
         [('?%s^{%s%s}' % (P, s, x), '\\P%s_{%s}' % (q, U[x])) for x in E3 for s, q in ('+p', '-q')] + [('?\\eta^%s_%s' % (x, s), '\\e%s_{%s}' % (q, U[x])) for x in E3 for s, q in ('+p', '-m')] + [('?\\eta_{%s%s}' % (s, x), '\\e%s_{%s}' % (q, U[x])) for x in E3 for s, q in ('+p', '-m')]
    def o(n, after, s, e, *m, v=''): return f(n, after, s, e, *m, LO, GL, [('?_{\\alpha', '_{\\beta')] if A else [], v=v)
    MG = 'manifest expressions for $G^{gh}$ are:'; OM = '\\Omega^{brane}&=&'
    AL = [('?\\alpha', '3')]
    out += [o('Ob', OM, '\\int d^p\\s', '} , \\\\', ('\\eta^\\beta\\', '\\eta^\\beta]')), o('Og', '\\Omega^{aux}&=&', '&=&', (' \\\\ \\nl' if A else ' + \\\\ \\nl') + ' &+&\\frac{1}{2}\\int'),
            o('Od', '\\Omega^{aux}&=&', '&+&\\frac{1}{2}', '. \\ea'),
            o('G0', MG, 'T_0^{gh}&=&', ' , \\\\'), *[o('G' + q, MG, 'T_j^{gh}&=&', ' , \\\\' if not A else ', \\\\ \\nl T', v='j' + q) for q in '12'], o('GA', MG, 'T_\\alpha^{A gh}&=&' if A else 'T_\\alpha^{gh}&=&', ' , \\\\', v='beta=3' if A else 'alpha=3'),
            o('Gab', MG, 'I^{ab}_{gh}&=&', ' , \\\\', v='A=1B=2'), o('Gr', MG, 'I^{-+}_{gh}&=&', '+ \\frac{1}{2}\\int'), o('Grd', MG, '{\\cal P}^{-a}\\eta_{-a}+ ', ' , \\\\'), o('Gp', MG, 'I^{+a}_{gh}&=&', ' , \\\\', v='A=1'), o('Gm', MG, 'I^{-a}_{gh}&=&', '+ \\\\ \\nl &+&\\int', v='A=1'), o('Gmd', MG, '&+&\\int', ' . \\ea', v='A=1'),
            o('Ot', 'can be represented also in the form', '+\\int d^p\\s\\p_j\\Bigl (', '\\Bigr )', v='j1')]
    out += [f('vec', 'For any Lorentz vector $A_\\mu$ we have', 'A_\\nu = ', ', \\ea', ('u_\\nu^+ A^-', '\\uAp '), ('u_\\nu^- A^+', '\\uAm '), ('u_\\nu^a A_a', '\\uAa '))] if p == '0' else []
    AP = 'it follows:'
    out += [f('cl', AP, '(\\s^\\mu)^{\\gamma\\beta}= ', '\\h', ('\\delta_\\alpha^\\beta\\eta^{\\mu\\nu}', '\\de ')), f('ss', AP, '(\\s_{\\mu_1 ... \\mu_{2s+1}})^{\\alpha\\beta}= ', '\\h', ('^s(\\s_{\\mu_1 ... \\mu_{2s+1}})^{\\beta\\alpha}', '\\st '), ('(-1)', '\\ms ')), f('sx', AP, '\\s^\\mu\\s^{\\nu_1 ... \\nu_n}=', '. \\ea', ('\\s^{\\mu\\nu_1 ... \\nu_n}', '\\sa '), ('\\sum_{k=1}^{n}(-1)^k\\eta^{\\mu\\nu_k} \\s^{\\nu_1 ... \\nu_{k-1}\\nu_{k+1} ... \\nu_n}', '\\sb '))]
    return out
# ---------------------------------------------------------------- the Lagrangian formulation: hep-th/9901153 (Y_J) and hep-th/9901160 (Pi_J); K = 0, 1, 2 -> the digits of einstein.py's P
def lag(p):
    A = p == 'A'; Y = '\\Pi' if A else 'Y'; out = []
    def g(n, after, s, e, *m, v=None): return f(n, after, s, e, *m, v=v)
    if not A: out += [f('Tj', 'the equalities:', 'T_j &=& ', ', \\h', ('p_{\\nu}\\p_j x^{\\nu}', '\\px '), ('p_{\\theta\\alpha}\\p_j \\theta^{\\alpha}', '\\pth ')), f('D', 'the equalities:', 'D_{\\alpha}&=& ', ' \\h', ('p_{\\theta\\alpha}', '\\pt '), ('(\\not{p}\\theta)_{\\alpha}', '\\pst '))]
    EM = 'The equations of motion which follow from the Hamiltonian'
    MU = [('?2\\mu^0p^\\nu(\\uz)', '2\\mz \\pn '), ('?2\\mu^0p^\\nu', '2\\mz \\pn ')] + [('?(\\mu\\s^\\nu\\theta%s)' % x, '\\mst%s ' % y) for x, y in (('(\\uz)', 'z'), ('(\\tau,\\us)', ''), ('', ''))]
    out += [g('emx', EM, '(\\pu-\\mu^j\\pj)x^\\nu&=&', ',\\h' if A else ',\\\\', MU), g('emp', EM, '(\\pu-\\mu^j\\pj)p_\\nu' + ('=' if A else '&=&'), ',\\\\', ('(\\pj\\mu^j)p_\\nu', '\\dmu \\pn ')),
            g('emt', EM, '(\\pu-\\mu^j\\pj)\\theta^{A\\alpha}&=&' if A else '(\\pu-\\mu^j\\pj)\\theta^\\alpha&=&', ',\\h' if A else ',\\\\', ('\\mu^\\alpha', '\\mal ')),
            g('emq', EM, '(\\pu-\\mu^j\\pj)p^A_{\\theta\\alpha}=' if A else '(\\pu-\\mu^j\\pj)p_{\\theta\\alpha}&=&', ' . \\ea', ('(\\pj\\mu^j)p_{\\theta\\alpha}', '\\dmu \\pt '), ('(\\mu\\not{p})_\\alpha', '\\mps '))]
    GS = 'the general solution of (\\ref{em}) is'; TA = [('?\\tau', '\\tz '), ('?x^\\nu(\\uz)', '\\xn '), ('?p_\\nu(\\uz)', '\\pn '), ('?p_{\\theta\\alpha}(\\uz)', '\\pt '), ('?\\theta^\\alpha(\\uz)', '\\tet '), ('?\\mu^\\alpha', '\\mal '), ('?(\\mu\\s^\\nu)_{\\alpha} p_{\\nu}(\\uz)', '\\mps ')]
    out += [g('gx1', GS, 'x^\\nu(\\tau,\\us)&=&', ', \\\\', MU, TA), g('gx2', GS, '\\nl &=&', ' \\\\', MU, TA), g('gp', GS, 'p_\\nu(\\tau,\\us)&=&', ' ,', MU, TA), g('gt', GS, '\\theta^{A\\alpha}(\\tau,\\us)=' if A else '\\theta^\\alpha(\\tau,\\us)&=&', ' ,\\\\', TA),
            g('gq', GS, 'p^A_{\\theta\\alpha}(\\tau,\\us)&=&' if A else 'p_{\\theta\\alpha}(\\tau,\\us)&=&', ' ,', TA)]
    G1 = 'This solution is given by'
    GI = [('?g^\\nu(w)', '\\gw '), ('?f^\\nu(w)', '\\fw '), ('?f_\\nu(w)', '\\fw '), ('?\\zeta^\\alpha(w)', '\\zw '), ('?\\zeta^{\\alpha}(w)', '\\zw '), ('?\\mu^{-1}(\\s)', '\\mi '), ('?h_\\alpha(w)', '\\hw '), ('?h^A_\\alpha(w)', '\\hw ')]
    J = lambda *x: [(a.replace('INT', q), b) for a, b in x for q in ('~\\int\\limits_{}^', '~\\int\\limits^')]
    I1 = J(('INT\\s\\frac{\\mu^0(s)}{\\mu^2(s)}ds', '\\ia '), ('INT\\s\\frac{\\mu^\\alpha(s)}{\\mu(s)}ds [\\s^\\nu\\zeta(w) ]_\\alpha', '\\ib '), ('INT\\s\\frac{(\\mu\\s^\\nu)_\\alpha(s)}{\\mu(s)}ds f_\\nu(w)', '\\ie '), ('INT\\s\\frac{(\\mu\\s^\\nu)_\\alpha(s)}{\\mu(s)}ds \\fw', '\\ie '), ('INT\\s\\frac{\\mu^\\alpha(s)}{\\mu(s)}ds', '\\id ')) + \
         [('~' + a + ' ds_1\\frac{(\\mu\\s^\\nu)_\\alpha(s_1)}{\\mu(s_1)} ' + b + '\\frac{\\mu^\\alpha(s)}{\\mu(s)}ds', '\\ic ') for a in ('\\int\\limits_{}^\\s', '\\int\\limits^\\s') for b in ('\\int\\limits_{}^{s_1}', '\\int\\limits^{s_1}')]
    out += [g('sx1', G1, 'x^\\nu(\\tau,\\s)&=&', ' ,\\\\', I1, GI), g('sp', G1, 'p_\\nu(\\tau,\\s)&=&', ' ,', GI), g('st', G1, '\\theta^{A\\alpha}(\\tau,\\s)&=&' if A else '\\theta^\\alpha(\\tau,\\s)&=&', ' ,\\\\', I1, GI), g('sq', G1, 'p^A_{\\theta\\alpha}(\\tau,\\s)&=&' if A else 'p_{\\theta\\alpha}(\\tau,\\s)&=&', ' .', I1, GI)]
    LD = 'rewrite the Lagrangian density (\\ref{a})' if A else 'the corresponding Lagrangian density'
    out += [g('Lx', LD, 'L=', ' ,' if A else ' .', ('\\mu^0', '\\mz '), ('?(\\pu-\\mu^j\\pj )x', '\\Dx_{A}'), ('?\\theta\\s (\\pu-\\mu^j\\pj )\\theta', '\\tDt_{A}'), ('^2', '\\sq '))] if 0 else [g('Lx', LD, 'L=', '^2', ('\\mu^0', '\\mz '), ('?(\\pu-\\mu^j\\pj )x', '\\Dx '), ('?\\theta\\s (\\pu-\\mu^j\\pj )\\theta', '\\tDt '))]
    VJ = 'V^J=' + ('\\bigl(' if A else '\\bigl (') + 'V^0,V^j'
    out += [g('V0', VJ, '\\Biggl(' if A else '\\Biggl (', ',', ('\\mu^0', '\\mz ')), g('Vj', VJ, '}},', ' \\ea' if A else '\\Biggr', (('?)', '') if A else ('?#', '')), ('\\mu^0', '\\mz '), ('\\mu^j', '\\mj '))]
    YY = '%s_{J}^{\\nu}=' % Y if not A else '\\Pi_J^\\mu='
    out += [g('Y', 'L=V^J' if A else 'Then, the action' if 0 else 'and \\ba\\nl', YY, '. \\ea' if not A else '\\h', ('?\\sum_{A=1}^N', ''), ('?\\p_{J} x^\\nu', '\\dx '), ('?\\pJ x^\\mu', '\\dx '), ('?(\\theta\\s^\\nu\\p_{J}\\theta)', '\\tdt '), ('?(\\theta\\s^\\mu\\pJ\\theta)', '\\tdt '))]
    SY = 'supersymmetry transformations, the fields'; th, nu = '\\theta', ('\\mu' if A else '{\\mu}')
    out += [g('sux', SY, '\\delta_\\eta x^\\mu=' if A else '\\delta_{\\eta}x^{\\mu}=', '\\h', ('?(\\theta\\s^\\mu\\delta_\\eta\\theta)', '\\tdt '), ('?(\\theta\\s^{\\mu}\\delta_{\\eta}\\theta)', '\\tdt '))]
    DI = 'density of weight $a$'; T0 = 'T^{J_1...J_r}_{K_1...K_s}[a]'
    out += [g('diff', DI, 'L_{\\varepsilon}%s= ' % T0, ' , \\ea', ('?\\label{r}', ''), ('?\\label{diff}', ''), ('\\varepsilon^L\\p_L ' + T0, '\\ta '), ('T^{J_1...J_r}_{KK_2...K_s}[a]\\p_{K_1}\\varepsilon^K+...+ T^{J_1...J_r}_{K_1...K_{s-1}K}[a]\\p_{K_s}\\varepsilon^K', '\\tb '),
                 ('T^{JJ_2...J_r}_{K_1...K_s}[a]\\p_J\\varepsilon^{J_1}-...- T^{J_1...J_{r-1}J}_{K_1...K_s}[a]\\p_J\\varepsilon^{J_r}', '\\tc '), ('a%s\\p_L\\varepsilon^L' % T0, '\\wa \\td '))]
    KA = 'variations of'; YS = '\\not{%s_J}' % Y; dk = '\\delta_\\kappa'
    out += [g('kt', KA, ' iV^J' if 0 else '=i(\\Gamma\\kappa' if 0 else '^\\alpha= ', ',\\h' if A else ',\\\\', ('V^J(%s\\kappa)^\\alpha' % YS, '\\VYk ')), g('kx', KA, dk + ' x^\\nu=', ', \\\\' if A else ',\\\\', ('?(\\theta\\s^\\nu\\delta_\\kappa\\theta)', '\\tdt ')),
            g('kV', KA, dk + ' V^K=', '. \\ea', ('V^K V^L', '\\Vk \\Vl_{P}' if 0 else '\\Vk '), ('(\\p_L\\theta\\kappa)', '\\Vdk ')),
            g('kY', 'we obtain:', '\\delta_\\kappa\\bigl(%s_J^\\nu %s_{K\\nu}\\bigr)=' % (Y, Y), '\\ea', ('\\p_J\\theta\\not{%s_K}+\\p_K\\theta\\not{%s_J}' % (Y, Y), '\\tYa +\\tYb '), ('\\delta_\\kappa\\theta', '')),
            g('kL', 'we obtain:', '\\delta_\\kappa L=', ' = 0', ('V^J %s_J^\\nu %s_{K\\nu}' % (Y, Y), '\\VYY_{P}'), ('\\delta_\\kappa V^K- 2V^K V^L(\\p_L\\theta\\kappa)', '\\dVq_{P}- 2\\Vq_{P}\\Vdk '), v='')]
    CK = 'the expressions:'
    out += [g('ck', CK, '\\kappa^{A\\alpha}=' if A else '\\kappa^\\alpha=', ',\\\\', ('V^K', ''), *[('~(\\p_K\\theta%s\\kappa_1%s)\\kappa_2^\\alpha-(\\p_K\\theta%s\\kappa_2%s)\\kappa_1^\\alpha' % (b, b, b, b), '\\ka -\\kb ') for b in ('', '^B')]),
            g('clam', CK, '\\lambda=', '\\h', ('?V^K(\\kappa_1\\not{%s_K}\\kappa_2)' % Y, '\\kYk '), ('?V^K(\\kappa_1^A\\not{%s_K}\\kappa_2^A)' % Y, '\\kYk ')), g('ce', CK, '\\varepsilon^J=', ' . \\ea', ('V^J\\lambda', '\\Vk \\lz '))]
    out += [g('lx', 'following transformations of the fields:', '\\delta_\\lambda x^\\nu(\\xi)=', '\\h', ('~(\\theta\\s^\\nu\\delta_\\lambda\\theta)', '\\tdt ')), g('lt', 'following transformations of the fields:', '\\delta_\\lambda\\theta^A(\\xi)=' if A else '\\delta_\\lambda\\theta(\\xi)=', ',\\h' if A else '\\h', ('\\lambda V^J\\p_J\\theta', '\\lz \\Vdt '))]
    if not A: out += [g('T', 'stress-energy tensor', 'T^J_K=', ' \\h', ('V^JY_K^\\nu', '\\Vk \\Yk '), ('\\delta_K^JV^LY_L^\\nu', '\\de \\VY '), ('V^MY_{M\\nu}', '')), g('Tr', 'stress-energy tensor', 'Tr(T)=', ' . \\ea', ('L', '\\Lz '), ('p', '\\pz '))]
    return out
# ---------------------------------------------------------------- the quantized null branes, hep-th/9711136: a, b, c = 1, 2; the sums over the modes k are done by nullquant.erl
UU = [('?\\underline{\\sigma_%d}' % k, '\\ul{\\sigma_%d}' % k) for k in (1, 2)]
def nq():
    def two2(a, b): return UU + two(a, b)
    def g(n, after, s, e, *m, v=None): return f(n, after, s, e, *m, v=v)
    QG = [('?(\\p_a P_0)\\eta^a', '\\dPz_{a}\\eh_{a}'), ('?P_b(\\p_a\\eta^b)', '\\Ph_{b}\\dE_{ba}'), ('?(\\p_b P_a)\\eta^b', '\\dP_{ab}\\eh_{b}'), ('?(\\p_a P_0)', '\\dPz_{a}'), ('?\\p_a\\eta^a', '\\dv '), ('?\\p_b\\eta^b', '\\dv '), ('?\\p_a\\eta^0', '\\dez_{a}'), ('?\\eta^0', '\\ez '), ('?\\eta^a', '\\eh_{a}'), ('?P_0', '\\Pz '), ('?P_a', '\\Ph_{a}'), ('?\\vf_0', '\\Tz '), ('?\\vf_a', '\\Tj_{a}')]
    LG = [('?(\\pa\\pu\\bar{\\eta_0})', '\\dPz_{a}'), ('?(\\p_b\\pu\\bar{\\eta_a})\\eta^b', '\\dP_{ab}\\eh_{b}'), ('?\\pu\\bar{\\eta_b}\\pa\\eta^b', '\\Ph_{b}\\dE_{ba}'), ('?\\pu\\bar{\\eta_0}', '\\Pz '), ('?\\pu\\bar{\\eta_a}', '\\Ph_{a}'), ('?\\pa\\eta^a', '\\dv '), ('?\\p_b\\eta^b', '\\dv '), ('?\\pa\\eta^0', '\\dez_{a}'), ('?\\eta^0', '\\ez '), ('?\\eta^a', '\\eh_{a}')]
    TO, SO, MO, AL, ST, AP = 'the constraints are given by the following brackets', 'the following general solution', 'where \\ba \\nl Q^S&=&', 'total generators $(7)$ is given by', 'they are respectively', 'there exist the solutions'
    U = '\\ul n'; out = []
    out += [g('psb', 'The algebra of the constraints $(2)$', '\\psi_a(\\underline{\\sigma_2})\\}& = &[', ']\\partial_a', two2('\\psi_0', '\\psi_0'), ('T^2', '\\tq ')), g('pss', 'The algebra of the constraints $(2)$', '\\psi_b(\\ul{\\sigma_2})\\}&= &[', '] \\partial_c', two2('\\delta_{a}^{c}\\psi_b', '\\delta_{b}^{c}\\psi_a')),
            g('phb', 'obey the Poisson bracket algebra', '=&[' if 0 else '\\varphi_a(\\underline{\\sigma_2})\\}& = &[', ']\\partial_a', two2('\\vf_0', '\\vf_0')), g('phs', 'obey the Poisson bracket algebra', '\\vf_b(\\ul{\\sigma_2})\\}&= &[', '] \\partial_c', two2('\\delta_{a}^{c}\\vf_b', '\\delta_{b}^{c}\\vf_a')),
            g('Q', 'Then the BRST charge is' if 0 else 'canonically conjugated.Then the BRST charge is', '\\int{d^p\\sigma\\{', '\\}}', QG, v=''), g('f0', TO, '\\{Q,P_0\\}_{pb}=', '=\\vf_0+', QG, v=''), *[g('f%d' % k, TO, '\\{Q,P_a\\}_{pb}=', '=\\vf_a+', QG, v='a%d' % k) for k in (1, 2)],
            g('g0', 'and the ghost part is', '\\mu^0[', ']', LG, v=''), *[g('g%d' % k, 'and the ghost part is', '+\\mu^a[', '] \\\\', LG, v='a%d' % k) for k in (1, 2)], g('L', 'where \\ba \\nl L=', 'L=', ' ,', ('(1/4\\mu^0)', '\\frac{1}{4\\mz }'), ('?(\\p_\\tau x-\\mu^a\\p_a x)^2', '\\sq ')),
            g('sx', SO, 'x^\\nu&=&', ' ,', ('y^\\nu(\\ul{z})', '\\yn '), ('g(\\tau)', '\\gt '), ('p^\\nu(\\ul{z})', '\\pn ')), g('se', SO, '\\eta^0&=&', ' ,', ('\\zeta^0(\\ul{z})', '\\ze '), ('g(\\tau)', '\\gt '), ('\\p_a\\eta^a(\\ul{z})', '\\dv ')), g('sP', SO, 'P_a&=&', ' . \\ea', ('\\Pi_a(\\ul{z})', '\\Pn '), ('g(\\tau)', '\\gt '), ('\\p_a P_0(\\ul{z})', '\\dPn ')),
            g('rel', 'by the equalities', '\\vf_a^{tot}=', ' . \\ea', ('\\phi_a^{tot}(\\ul{z})', '\\fa '), ('g(\\tau)', '\\gt '), ('\\p_a\\phi_0^{tot}(\\ul{z})', '\\dfz '))]
    SK = [('?\\sum_{\\ul k\\in Z^p}', ''), ('?\\sum_{\\ul k\\in Z^P}', '')]
    out += [g('Cn', MO, 'C_{\\ul n}&=&', ', \\\\', ('(2\\pi)^p', '\\tp '), SK, ('p^{\\nu}_{\\ul k}p_{\\nu,\\ul n-\\ul k}', '\\pp ')), g('Dn', MO, 'D_{a,\\ul n}&=&', ' , \\\\', SK, ('(n_a-k_a)', '(\\nna -\\kka )'), ('~p^{\\nu}_{\\ul k}x_{\\nu,\\ul n-\\ul k}', '\\px ')),
            g('Cg', MO, 'C^{gh}_{\\ul n}&=&', ' , \\\\', SK, ('(n_a - k_a)', '(\\nna - \\kka )'), ('~b_{\\ul n +\\ul k}\\bar{c}^{a}_{-\\ul k}', '\\bc ')),
            g('Dg', MO, 'D^{gh}_{a,\\ul n}&=&', ' \\ea', SK, ('(n_a - k_a)', '(\\nna - \\kka )'), ('~b_{\\ul n +\\ul k}c_{-\\ul k}', '\\bc '), ('~(\\delta_{a}^{c}n_b -\\delta_{b}^{c}k_a)', '(\\dac \\nnb - \\dbc \\kka )'), ('~\\bar{b}_{c,\\ul n +\\ul k}\\bar{c}^{b}_{-\\ul k}', '\\bbc ')),
            g('aCD', AL, '&= &', ' ,', ('(n_{a}-m_{a})', '(\\nna -\\mma )'), ('C_{\\ul{n}+\\ul{m}}^{tot}', '\\Ct ')), g('aDD', AL, '\\ul m}^{tot}\\}_{pb}&= &-i(\\delta' if 0 else 'D_{b,\\ul m}^{tot}\\}_{pb}&= &', ' . \\ea', ('~(\\delta^{c}_{a}n_{b}-\\delta^{c}_{b}m_{a})', '(\\dac \\nnb -\\dbc \\mma )'), ('D_{c,\\ul n +\\ul m}^{tot}', '\\Dt '))]
    N = [('?\\delta_{n+m,0}', ''), ('?D', '\\DD '), ('?n', '\\nna ')]
    out += [g('c', ST, 'c=', ' \\h', N), g('cg', ST, 'c^{gh}=', ' .', N), g('cC', 'the quantum constraint algebra has the form', 'C_{n+m}^{tot}+', ' ,', ('?\\alpha', '\\al '), N), g('cD', 'the quantum constraint algebra has the form', 'D_{n+m}^{tot}+', ' . \\ea', ('?\\beta', '\\be '), N), g('dim', '$string-like$ or $Weyl$ $ordering$, one derives', '$D=', '$', ('p', '\\pz ')),
            g('da', AP, 'd_{a}(\\ul n,\\ul m)&=&', ' \\delta', ('\\alpha', '\\al '), ('n_a', '\\nna ')), g('dab', AP, 'd_{ab}(\\ul n,\\ul m)&=&', '\\delta', ('\\beta_{a}n_b + \\beta_{b}n_a', '\\bea \\nnb + \\beb \\nna ')),
            g('sC', 'non-trivial central extensions (no summation', 'A_{\\ul n +\\ul m}+', '\\delta', ('q_{a}n_{a}^2+r_{a}', '\\qa \\nna ^2+\\ra '), ('n_{a}', '\\nna ')), g('sD', 'non-trivial central extensions (no summation', 'B_{a,\\ul n +\\ul m}+', '\\delta', ('s_{a}n_{a}^2 + t_{a}', '\\sa \\nna ^2 + \\ta '), ('n_{a}', '\\nna ')),
            g('s12', '$(9)$, i.e. equivalent', 'T_{a}^{A}(\\ul \\sigma_2)\\}&=& [', ']', two('T_0', 'T_0'))]
    return out
RULES = {'hep-th/9806134': ham('0'), 'hep-th/9901160': ham('A') + lag('A'), 'hep-th/9901153': lag('0'), 'hep-th/9711136': nq()}
