"""Rules for hep-th/0511253, hep-th/0605157: membranes on a G2 manifold and the strings and D2-branes of its type IIA reduction. Squares of
vectors: Va = |L1 x L2|, Vb = |(L1 x L2) x P|, Vn = |L1|, Vp = L1.P, Vq = L0.L1, Vz = |L0|, Pb = |P|; Dr, Do = Delta r, Delta r_1; lz = lambda^0; Lz = Lambda_0^0.
0511253: Lp, Lm = Lambda_0^+, ^-; Lq, Lo = Lambda_1^+, ^-; Ls = Lambda_1^6; Lw, Lv = Lambda_1^psi, Lambda_0^psi.
0605157: ap, am, ad = the squares Lambda_+^2, Lambda_-^2, Lambda_D^2 of the case (with a bar, tilde, check, hat); bp, bm = Lambda_{1+}^2, Lambda_{1-}^2;
La, Lb = the two angular velocities; Lw = the winding; pa, pb = the two angular momenta; pz, ta, tb, tz = psi_1^0, theta_1^0, theta_2^0, theta^0."""
V = [('~\\nl', ''), ('~(3/2l)', '(\\frac{3}{2l})'), ('~\\left[\\left(\\mathbf{\\Lambda}_1\\times\\mathbf{\\Lambda}_2\\right)\\times\\mathbf{P}\\right]^2', '(\\Vb ^2)'), ('~\\left(\\mathbf{\\Lambda}_1\\times\\mathbf{\\Lambda}_2\\right)^2', '(\\Va ^2)'),
     ('~\\mid\\mathbf{\\Lambda}_1\\mid', '\\Vn '), ('~\\left(\\mathbf{\\Lambda}_1.\\mathbf{P}\\right)^2', '(\\Vp ^2)'), ('~\\left(\\mathbf{\\Lambda}_0.\\mathbf{\\Lambda}_1\\right)^2', '(\\Vq ^2)'),
     ('~\\mathbf{\\Lambda}_1^2', '(\\Vn ^2)'), ('~\\mathbf{\\Lambda}_0^2', '(\\Vz ^2)'), ('~\\mathbf{P}^2', '(\\Pb ^2)'), ('~\\det M_{ij}', '\\Md '), ('~\\Lambda_0^0', '\\Lz '), ('~\\lambda^0', '\\lz '),
     ('~\\Delta r_1', '\\Do '), ('~\\Delta r', '\\Dr '), ('?\\mbox{}_2F_{1}', '\\hyp ')]
W = '\\prod_{\\alpha=1}^{3}'
G1 = [('~' + W + '\\left(3l-w_{\\alpha}\\right)', '(3l-w_1)(3l-w_2)(3l-w_3)')] + V + \
     [('~' + W + '\\left(1+\\frac{%s}{3l-w_{\\alpha}}\\right)^{1/2}' % d, ''.join('(1+\\frac{%s }{3l-w_%d})^{1/2}' % (d, i) for i in (1, 2, 3))) for d in ('\\Dr', '\\Do')] + \
     [('~\\Lambda_0^' + a, b) for a, b in (('+', '\\Lp '), ('-', '\\Lm '), ('{\\psi}', '\\Lv '))] + [('~\\Lambda_1^' + a, b) for a, b in (('+', '\\Lq '), ('{+}', '\\Lq '), ('-', '\\Lo '), ('6', '\\Ls '), ('{\\psi}', '\\Lw '))] + \
     [('~P^2_{\\theta}', '\\pa ^2'), ('~P^2_{\\tilde{\\theta}}', '\\pb ^2'), ('~P_{\\theta}', '\\pa '), ('~P^2_{+}', '\\pp ^2'), ('~P^2_{-}', '\\pm ^2'), ('~P_{+}', '\\pp '), ('~P_{-}', '\\pm '), ('~P_+', '\\pp '), ('~P_-', '\\pm '), ('~P_{\\psi}', '\\ps ')]
E = '.\\ea'; N = '\n\\\\ \\nl &&'; Q = N + '='; NQ = '=' + N; S = '\\s'
def r(name, after, start, end, *more): return (name, after, start, end, list(more) + G1)
def two(name, after, start, end, mid=Q): return [r(name + 'A', after, start, mid), r(name + 'B', after, mid, end)]
def pm(s): return [('?\\Lambda_0^\\pm', '\\Lambda_0^' + s), ('?\\Lambda_0^{\\pm}', '\\Lambda_0^' + s)]
def rel(name, lab): return [r(name + 'x', lab, '&&', '\n\\\\'), r(name + 'y', lab, '&&-', '= 0')]
R1 = [
 r('g6', '\\label{G2-g}', '(g^5)^2+', '(g^6)^2'), r('g6i', 'asymptotic behavior of the metric at infinity', '\\right]+', '(g^6)^2'), *[r('m' + x, '\\label{G2-2}', x + '&=&', e) for x, e in (('A', ',\\h'),)], r('mB', '\\label{G2-2}', 'B=', ',\n'), r('mC', '\\label{G2-3}', 'C&=&', ',\\h D'),
 r('K1', '\\label{cm1}', 'K_{rr}=', ',\\\\'), r('V1', '\\label{cm1}', '\\nl\n&&V=', E),
 r('r1a', 'one obtains the turning points of the effective', 'r_{max}=r_1=', '>3l'), r('r2a', 'one obtains the turning points of the effective', 'r_2=', '<0'), r('u0', '\\label{u02}', '\\nl &=&', '. \\ea'),
 r('s1', 'following expression for the membrane solution', 'dt=', ',\\ea'), r('n1z', 'leads to ($\\Delta r_1', 'dt=', NQ), r('n1A', 'leads to ($\\Delta r_1', ',1\\right)=', Q), r('n1B', 'leads to ($\\Delta r_1', Q, E),
 r('EP', '\\label{EP1}', '-P_0=', ',\\h'), *two('p1', '\\label{EP1}', 'B^2(t)dt=', E),
 r('l1n', 'the condition (\\ref{nc1}) reduces to', '=', ',\\ea'), r('l1p', '$P_{\\theta}$, takes the form', 'P_{\\tilde{\\theta}}=', E), *rel('Eg1', '\\label{Eg1}'),
 r('e1', '\\label{p1}', '=', E), r('e2', '\\label{p2}', '=', E), r('e3', '\\label{p3}', '=', E),
 r('r1b', 'The turning points are given by', 'r_{max}=r_1=', ',\n'), r('r2b', 'The turning points are given by', 'r_2=', ', \\h k'), r('kk', 'The turning points are given by', 'k=', '\\in'),
 r('s1g', 'the solution for $\\s(r)$ is', 'dt=', E), r('n1gA', '(\\ref{nc}) reads \n', '&&', NQ), r('n1gB', '(\\ref{nc}) reads \n', NQ, '=1'), *two('ps', 'are always valid', 'P_{\\tilde{\\theta}}\\right)=', ',\\ea'), *two('pd', '\\label{cmomg1t1}', 'P_{\\tilde{\\theta}}\\right)=', E),
 r('l1g', 'The normalization condition (\\ref{ncg1}) gives', '=', ',\\ea'), *[r('l1' + n, 'whereas (\\ref{cmomg1t1})', '=', E, *pm(s)) for n, s in (('s', '+'), ('d', '-'))], *rel('Egg1', '\\label{Egg1}'),
 r('g1', 'now generalize to', 'E^2=', ',\\\\'), r('g2', 'now generalize to', 'E^2 =', ',\\\\'), r('g3', '\\label{sscb}', 'E^2=', E), r('c1A', '\\label{sg1SCl}', '(r)&=&', '\n\\\\ \\nl &=&'), r('c1B', '\\label{sg1SCl}', '\n\\\\ \\nl &=&', E),
 # second
 r('K2', 'For the present case, the Lagrangian (\\ref{old}) reduces', 'K_{rr}=', ',\\\\'), r('V2', 'For the present case, the Lagrangian (\\ref{old}) reduces', 'V=U=', E), r('r1c', 'are given by\n\\ba\\nl &&r_{min}=3l,\\h  \nr_{max}=r_1=l\\left(2\\sqrt{1+\\frac{3v', 'r_{max}=r_1=', '>3l'), r('r2c', '\\label{r\'II}', 'r_2=', '<0'),
 r('s2', 'we obtain the membrane solution', 'dt=', E), r('n2A', 'relation between the parameters', '&&', Q), r('n2B', 'relation between the parameters', Q, '=1'), *two('p2', 'the following result for $P_{\\theta}=P', 'P_{\\tilde{\\theta}}=', E),
 r('l2n', 'In the semiclassical limit, (\\ref{nc2})', '^2=', ',\n'), r('l2p', 'In the semiclassical limit, (\\ref{nc2})', 'P_{\\tilde{\\theta}}=', E), r('E2', '\\label{EPc2}', '=', E),
 r('c2A', 'limit of the membrane solution (\\ref{s2})', '(r)=', '\n\\\\'), r('c2B', '\\label{SCls2}', '=', E),
 # third
 r('K3', '$\\mathcal{P}^2_\\mu\\equiv 0$. ', 'K_{rr}=', ',\\\\'), r('V3', '$\\mathcal{P}^2_\\mu\\equiv 0$. ', 'V=U=', E), r('r1d', 'obtained from (\\ref{00e}), read', 'r_{max}=r_1=', '>3l'),
 r('s3', '\\label{s3}', 'dt=', E), r('n3A', '\\label{nc3}', '&&', NQ), r('n3B', '\\label{nc3}', NQ, '=1'), r('p3A', '\\label{cmom3}', 'P_+ =', NQ), r('p3B', '\\label{cmom3}', NQ, E),
 r('l3n', '(\\ref{nc3}) and (\\ref{cmom3}) reduce to', '\\right]^{3/2}=', ',\n'), r('l3p', '(\\ref{nc3}) and (\\ref{cmom3}) reduce to', 'P_+ =', E),
 r('E3', '\\label{EPc3}', 'E^2=', E), r('E3q', '(\\ref{EPc3}) can be rewritten', 'E=', E), r('c3A', '\\label{s3scl}', '(r)=', NQ), r('c3B', '\\label{s3scl}', NQ, E),
 # fourth
 r('K4', 'are given by (\\ref{cm1})', 'K_{rr}=', ',\\\\'), r('V4', 'are given by (\\ref{cm1})', '\\nl\n&&V=', E), r('r1e', 'constraint (\\ref{00e}) now are', 'r_{max}=r_1=', '>3l'),
 r('s4', '\\label{s4}', 'dt=', E), r('n4A', '\\label{nc4}', '&&', NQ), r('n4B', '\\label{nc4}', NQ, '=1'), r('p4A', 'as a consequence of $\\Lambda_0^-=0$', 'P_+ =', '=\\\\ \\nl'), r('p4B', 'as a consequence of $\\Lambda_0^-=0$', '=\\\\ \\nl', E),
 r('l4n', '(\\ref{nc4}) and (\\ref{cmom4}) simplify to', '\\right]=', ',\n'), r('l4p', '(\\ref{nc4}) and (\\ref{cmom4}) simplify to', 'P_+ =', E), r('Eg4x', 'as a function of $\\mathbf{P}$ and $P_+$', '&&', '\n\\\\'), r('Eg4y', '\\label{Eg4}', '&&-', '= 0'),
 r('e41', '\\label{p41}', '=', ',\\ea'), r('e41q', '\\label{p41}', '\nE=', E), r('e42', '\\label{p42}', '=', E), r('e43', '\\label{p43}', '=', E), r('c4A', 'the membrane solution (\\ref{s4})\n', '(r)=', Q), r('c4B', 'the membrane solution (\\ref{s4})\n', Q, E),
 *[r('q' + str(i), 'the solutions of the equation $r\'=0$ are', 'r_%s=' % i, ',\n') for i in (1, 2, 3, 4)], r('qu', 'the solutions of the equation $r\'=0$ are', 'u^2=\\left(', '\\right)^2,'), r('ql', 'the solutions of the equation $r\'=0$ are', ',\\h \\Lambda^2=\\left(', '\\right)^2'),
 r('s4g', 'the following solution for $\\s(r)$', 'dt=', E), r('n4gA', '\\label{nc4g}', '&&', NQ), r('n4gB', '\\label{nc4g}', NQ, '=1'), r('n4gC', '\\label{nc4g}', NQ, '=1', *[('\\left(1+ \\frac{\\Delta r}{%s}' % x, '\\left(1+ \\frac{\\Delta r_1}{%s}' % x) for x in ('2l', '4l', '6l', '3l-r_2', '3l-r_3', '3l-r_4')]),
 r('p4gA', '\\label{cmom4g+}', 'P_+=', NQ), r('p4gB', '\\label{cmom4g+}', NQ, ',\\ea'), r('m4gA', '\\label{cmom4g-}', 'P_-=', NQ), r('m4gB', '\\label{cmom4g-}', NQ, E),
 r('l4gn', 'reduce correspondingly to', '=', ',\\h'), r('l4gp', 'reduce correspondingly to', 'P_+ =', ',\\\\'), r('l4gm', 'reduce correspondingly to', 'P_- =', E), r('Egg4x', 'conserved charges $\\mathbf{P}$, $P_+$ and $P_-$', '&&', '\n\\\\'), r('Egg4y', '\\label{Egg4}', '&&-', '= 0'),
 r('g41', '\\label{p41g}', '=', ',\\ea'), r('g41q', '\\label{p41g}', '\nE=', E), r('g41e', 'neglecting the higher order terms, one arrives at', 'E=', E), r('g42', '\\label{p42g}', '=', E), r('g43', '\\label{p43g}', '=', E),
 r('c4gA', 'the membrane solution (\\ref{s4g})', '(r)=', Q), r('c4gB', 'the membrane solution (\\ref{s4g})', Q, E),
 r('El', 'the following equality holds', 'E_l=', '.\\ea', ('(P_{\\theta}^{l})', '(P_{\\theta})')), r('Es', '\\Delta r_1\\to 0$, one obtains', 'E_s=', '.\\ea', ('(P_{\\theta}^{s})', '(P_{\\theta})')), r('Er', 'ratio of the two energies', 'E_l/E_s=', '(P'),
 # fifth .. eighth
 r('K5', '$\\mu=(0,I,\\psi,-,+)$', 'K_{rr}=', ',\\\\'), r('V5', '$\\mu=(0,I,\\psi,-,+)$', 'V=U=', E), r('s5', 'The solution (\\ref{gf}) now reads', 'dt=', ',\\ea'), r('w5', 'are the zeros of the polynomial', '\\nl', '=\n'),
 r('n5A', '(t-w_1)(t-w_2)(t-w_3)', '&&', NQ), r('n5B', '(t-w_1)(t-w_2)(t-w_3)', NQ, '=1.'), *two('p5', 'conserved momentum $P_+\\equiv P_{\\phi_+}$', 'P_+=', E), r('E5', 'dependence of the energy on $\\mathbf{P}$ and $P_+$:', '=', ',\\ea'),
 *two('c5', 'which is of the same type as (\\ref{EPc2})', '(r)=', E), r('E6', 'one arrives at the same semiclassical behavior:', '=', E),
 r('K7', 'The effective Lagrangian (\\ref{old}) now reads', 'K_{rr}=', ',\\\\'), r('V7', 'The effective Lagrangian (\\ref{old}) now reads', 'V=U=', E), r('r1f', 'For the solutions of the equation', 'r_{max}=r_1=', '>3l'), r('s7', 'we find the following explicit expression', 'dt=', ',\\ea'),
 *[r('w7' + n, 'where $w_{\\pm}$ are given by', '=', E, ('\\pm', s)) for n, s in (('p', '+'), ('m', '-'))], r('n7A', 'The normalization condition (\\ref{nc}) gives:', '&&', Q), r('n7B', 'The normalization condition (\\ref{nc}) gives:', Q, '=1'),
 *two('p7', 'following result for $P_{\\psi}$', 'P_{\\psi}=', E), r('E7', 'Based on the above expressions, in the semiclassical', '=', E), *two('c7', 'same type of semiclassical behavior as the one in', '(r) =', E),
 r('K8', 'the reduced Lagrangian', 'K_{rr}=', ',\\\\'), r('V8', 'the reduced Lagrangian', 'V=U=', '=\n'), *[r('r8' + n, 'the reduced Lagrangian', 'r_{\\pm}=', E, ('\\pm', s)) for n, s in (('p', '+'), ('m', '-'))],
 r('r8a', '\\paragraph{1. $(', 'r_{max}=r_1=', ',\\h'), r('r8b', '\\paragraph{2. $(', 'r_1=', ',\n'), r('r8c', '\\paragraph{3. $(', 'r_1=', ',\n'), r('r8d', '\\paragraph{3. $(', 'r_2=', E),
 r('s8', 'For the present embedding, the membrane solution (\\ref{gf}) has', '\\nl &&=', ',\\ea'), r('n8A', 'and the normalization condition (\\ref{nc}) reads\n\\ba\\nl &&\\frac{32', '&&', '\n \\\\ \\nl &&='), r('n8B', 'F_D^{(1)}\\left(1;1/2;3/2;-', '\\nl &&=  ', Q), r('n8C', '\\mbox{}_2F_{1}\\left(1/2,1/2;3/2;\\frac{1}', Q, '=\\pi', ('\\arcsin\\left(1+\\frac{3l-r_2}{\\Delta r_1}\\right)^{-1/2}', '\\arcsin\\left(\\left(1+\\frac{3l-r_2}{\\Delta r_1}\\right)^{-1/2}\\right)')),
 *two('p8', 'the computation of the conserved momenta $P_\\pm', 'P_+ =', ',\\ea'), r('m8A', 'the computation of the conserved momenta $P_\\pm', 'P_- =', Q), r('m8B', 'F_D^{(3)}\\left(1;-1,-1,1/2;3/2;-\\frac{\\Delta r_1}{2l},-\\frac{\\Delta r_1}{6l}', Q, E),
 r('l8n', 'expressions for the normalization condition and', '\\ba\\nl', '=1'), *[r('l8' + n, 'expressions for the normalization condition and', 'P_\\pm =', E, *pm(s)) for n, s in (('p', '+'), ('m', '-'))], r('E8', '$E$, $\\mathbf{P}$ and $P_\\pm$: ', '=', E),
 r('c8A', 'It is the simplest one', '(r) =', Q), r('c8C', '\\mbox{}_2F_{1}\\left(1/2,1/2;3/2;\\frac{\\Delta r^2}{\\Delta r_1^2}\\right)', Q, E), r('c8D', 'it can be inverted to give', '=', E, ('\\sigma\\right]', '\\si\\right]')),
]

T = [('?v+}', 'v_+}'), ('?v-}', 'v_-}'), ('?w+}', 'w_+}'), ('?w-}', 'w_-}'), ('?u+}', 'u_+}'), ('?u-}', 'u_-}')] + V + [('~{\\Do }}\\frac{1}{1+', '{\\Do }},\\frac{1}{1+')] + \
    [('~%s_{1%s}^2' % (h, s), b) for h in ('\\hat{\\Lambda}', '\\Lambda') for s, b in (('+', '\\bp '), ('-', '\\bm '))] + \
    [('~%s_%s^2' % (h, s), b) for h in ('\\bar{\\Lambda}', '\\tilde{\\Lambda}', '\\check{\\Lambda}', '\\hat{\\Lambda}', '\\Lambda') for s, b in (('+', '\\ap '), ('-', '\\am '), ('{+}', '\\ap '), ('{-}', '\\am '), ('D', '\\ad '))] + \
    [('~\\Lambda_%s^%s' % (i, x), y) for i, x, y in (('0', '{\\theta_1}', '\\La '), ('0', '{\\theta_2}', '\\Lb '), ('0', '{\\phi_1}', '\\La '), ('0', '{\\phi_2}', '\\Lb '), ('0', '{\\theta}', '\\La '), ('0', '{\\phi}', '\\Lb '), ('0', '\\phi', '\\Lb '),
                                                      ('1', '{\\theta}', '\\Lw '), ('1', '{\\phi}', '\\Lw '), ('1', '\\phi', '\\Lw '))] + \
    [('~\\psi_1^0', '\\pz '), ('~\\theta_1^0', '\\ta '), ('~\\theta_2^0', '\\tb '), ('~\\theta^0', '\\tz ')] + \
    [('~P^2_{%s}' % x, y + '^2') for x, y in (('\\theta_1', '\\pa '), ('\\theta_2', '\\pb '), ('\\theta', '\\pa '), ('\\phi', '\\pb '))] + \
    [('~P_{%s}' % x, y) for x, y in (('\\theta_1', '\\pa '), ('\\theta_2', '\\pb '), ('\\phi_1', '\\pa '), ('\\phi_2', '\\pb '), ('\\psi_1', '\\pb '), ('\\theta', '\\pa '), ('\\phi', '\\pb '))] + \
    [('~%s_{%s%s}^D' % (h, x, i), '\\I' + x + ' ') for h in 'IJK' for x in 'ABD' for i in '12'] + [('~K^D_{%s2}' % x, '\\I' + x + ' ') for x in 'ABD'] + [('~%s_%s' % (h, x), '\\I' + x + ' ') for h in 'IJK' for x in 'ABD']
def u(name, after, start, end, *more): return (name, after, start, end, list(more) + T)
def upm(name, after, start, end): return [u(name + 'p', after, start, end, ('\\pm', '+')), u(name + 'm', after, start, end, ('\\pm', '-'))]
DS = [('~-(dx^0)^2 + \\delta_{IJ}dx^I dx^J', '\\xf ')] + [('~d%s d%s' % (a, b), '(%s %s)' % (c, d)) for a, c in (('\\theta_1', '\\xa '), ('\\phi_1', '\\xa ')) for b, d in (('\\theta_2', '\\xb '), ('\\phi_2', '\\xb '))] + \
     [('~d\\theta_1^2', '(\\xa ^2)'), ('~d\\theta_2^2', '(\\xb ^2)'), ('~d\\phi_1^2', '(\\xa ^2)'), ('~d\\phi_2^2', '(\\xb ^2)'), ('~dr^2', '(\\xr ^2)')]
PI = '\\frac{P_I}{\\Lambda_0^I}'; KR = '\\tilde{K}_{rr}='; VR = '\\tilde{V}='
def kv(n, after): return [u('K' + n, after, KR, ',\\\\'), u('V' + n, after, VR, ',\\ea' if n in '2346' else '.\\ea' if n == '1' else ',\\ea')]
R2 = [
 *[u('m%d' % i, '\\paragraph{%d. $\\psi_1$' % i, 'ds^2 &=&', E, *DS) for i in (1, 2, 3)],
 u('U1', 'From the first constraint in (\\ref{ecs})', "r'^2-\n", '=0'), *upm('a1', '\\label{vL1}', '&&\\Lambda_{\\pm}^2=', ',\\ea'), u('r1', '\\label{vL1}', 'r_{max}=r_1=', '>3l'), u('r2', '\\label{mm}', 'r_2=', '<0'), u('k', '\\label{mm}', '\\h k=', E),
 u('s1', '\\label{ssG1}', '&&\\xi^1(r)=', ',\\ea'), u('EP1', '\\label{EP1}', '&=&', ',\\ea'), u('Pa1', '\\label{pt12}', '&&P_{\\theta_1}=', ',\\\\'), u('Pb1', '\\label{pt12}', '&&P_{\\theta_2}=', ',\\ea'), u('IA', '\\label{IA}', '&=&', ',\\ea'), u('IB', '\\label{IB}', '&=&', E),
 u('l1E', '$r_1\\to\\infty$. In this limit,', '=\\frac{P_I}{\\Lambda_0^I}=', ',\n\\h'), u('l1I', '$r_1\\to\\infty$. In this limit,', 'I_A=I_B=', ',\n\\ea'), u('EG1', '\\label{EG1}', 'E^2=', ',\\h'),
 u('U2', "\\label{ecG3'}", 'mathcal{U}=', '=0', ("\\frac{r_0^{1/2}}{C}r'^2-", '')), *upm('a2', "\\label{ecG3'}", '&&\\bar{\\Lambda}_{\\pm}^2=', ',\n\\\\'), u('d2', '\\label{LBar}', '&&\\Lambda_D^2=', E), u('s2', "\\label{ssG3'}", '&&\\xi^1(r)=', E), u('EP2', '\\label{EP2}', '&=&', E),
 u('Pa2', '\\label{am12}', '&=&', ',\n\\\\'), u('Pb2', '\\label{am12}', 'P_{\\phi}&=&', ', \\ea'), u('JA', '\\label{JA}', '&=&', ',\\ea'), u('JB', '\nJ_B&=&', '&=&', ',\\ea'), u('JD', '\\ba\\nl J_D\n', '&=&', E), u('EG3', "\\label{EG3'}", 'E^2=', E),
 u('U3', "\\label{ecG2'}", 'mathcal{U}=', '=0', ("\\frac{r_0^{1/2}}{C}r'^2-", '')), *upm('a3', "\\label{ecG2'}", '&&\\tilde{\\Lambda}_{\\pm}^2=', ',\n\\\\'), u('d3', '\\label{LTilde}', '&&\\tilde{\\Lambda}_D^2=', E), u('Pa3', '\\label{Pf1}', '&=&', ',\\ea'), u('Pb3', '\\label{Pf2}', '&=&', ',\\ea'),
 u('EG2', "\\label{EG2'}", 'E^2&=&', ',\\ea'), u('De', "\\label{EG2'}", '\\Delta=', E), u('pc2', "\\label{pc2G'}", 'E^2&=&', ',\\ea'), u('pc3', "\\label{pc3G'}", 'E^2=', E), u('pch', "\\label{pc3G'h}", 'E^2=', E),
 u('M', '\\label{DM}', 'M=', E), *kv('1', 'The metric induced on the D2-brane worldvolume is \\ba\\nl\n&&G_{00}=-r'), u('x1', 'expression for the D2-brane solution', 'dt=', E), u('DE1', '\\label{DEP1}', PI + '=', ',\\ea'), u('DPa1', '\\label{Dpt12}', '&&P_{\\theta_1}=', ',\\\\'), u('DPb1', '\\label{Dpt12}', '&&P_{\\theta_2}=', ',\\ea'),
 u('DA1', '\\label{IDA1}', '&=&', ',\\ea'), u('DB1', '\\label{IDB1}', '&=&', E), u('lDE', 'In the semiclassical limit, (\\ref{DEP1})', PI + '=', ',\n'), u('lDI', 'In the semiclassical limit, (\\ref{DEP1})', 'I_{B1}^D=', E), u('ED1x', '\\label{ED1}', '\\label{ED1}', ' -\\frac'), u('ED1y', '\\label{ED1}', '^2 -', '= 0'),
 u('ED1c', '(\\ref{ED1})\nreduces to', 'E^2=', E), *kv('2', 'For the present case, the Lagrangian (\\ref{old}) reduces to'), *upm('b2', 'For the present case, the Lagrangian (\\ref{old}) reduces to', '\\Lambda_{1\\pm}^2=', ',\\h'), *upm('c2', 'For the present case, the Lagrangian (\\ref{old}) reduces to', '\\check{\\Lambda}_{\\pm}^2=', E),
 u('x2', 'we obtain the D2-brane solution', '&&\\xi^2(r)=', ',\\ea'), u('po', 'are the zeros of the polynomial', '\\ba\\nl\n', '=(t'), u('DE2', '\\label{DEP2}', PI + '=', ',\\ea'), u('DP2', '\\label{DEP2}', '\nP_{\\theta}=', ',\\ea'), u('DA2', '&&I_{A2}^D=', '&&I_{A2}^D=', ',\\ea'), u('DB2', '&&I_{B2}^D=', '&&I_{B2}^D=', E), u('ED2', '\\label{ED2}', 'E^2=', E),
 *kv('3', '(\\ref{DA3}) is analogous to'), u('DPa3', '(\\ref{Dcm}) gives\n\\ba\\nl\n', '&=&', ',\n\\\\'), u('DPb3', '(\\ref{Dcm}) gives\n\\ba\\nl\n', 'P_{\\phi}&=&', ', \\ea'), u('DD1', 'J_{D1}^D&=&', '&=&', E), u('ED3x', 'the following energy-charge relation\nholds', '\\ba\\nl', '\n='), u('ED3y', 'the following energy-charge relation\nholds', '\n=', E),
 *kv('4', 'For the ansatz (\\ref{DA4})'), u('L4', '\\ba\\nl \\Lambda^2=', 'Lambda^2=', E), u('r4', 'turning points of the periodic motion now are', 'r_{max}=r_1=', '=-r_2'), u('x4', 'one obtains the solution:', '&&\\xi^2(r)=', ',\\h'), *upm('w4', '\\label{D2s4}', 'w_{\\pm}=', E),
 u('DE4', '\\label{DEP4}', PI + '=', ',\\ea'), u('DP4', '\nP_\\phi=\\sin^2', '\nP_\\phi=', ',\\ea'), u('DA4', 'J_{A2}^D=', 'J_{A2}^D=', ',\\ea'), u('DB4', 'J_{B2}^D=', 'J_{B2}^D=', ',\\ea'), u('DD4', 'J_{D2}^D=', 'J_{D2}^D=', E), u('ED4', '\\label{ED4}', '\nE^2=', E),
 *kv('5', 'The D2-brane Lagrangian (\\ref{old}) now reads'), u('DPa5', '\\label{D5Pf1}', '&=&', ',\\ea'), u('DPb5', '\\label{D5Pf2}', '&=&', ',\\ea'), u('ED5x', '\\label{ED5}', '&&', ' =\\\\'), u('ED5y', '\\label{ED5}', ' =\\\\ \\nl\n', E),
 *kv('6', 'For this embedding, the Lagrangian'), *upm('b6', 'For this embedding, the Lagrangian', '&&\\hat{\\Lambda}_{1\\pm}^2=', ',\\\\'), *upm('c6', 'For this embedding, the Lagrangian', '&&\\hat{\\Lambda}_\\pm^2=', ',\\\\'), u('d6', 'For this embedding, the Lagrangian', '&&\\hat{\\Lambda}_D^2=', E),
 u('x6', 'In accordance with (\\ref{D1dc}), one obtains', '&&\\xi^2(r)=', ',\\ea'), *upm('u6', 'In accordance with (\\ref{D1dc}), one obtains', '\nu_\\pm=', E), u('DE6', '\\label{DEP6}', PI + '=', ',\\ea'), u('DP6', '\\label{DEP6}', 'P_{\\phi_2}=\\\\', ',\\ea'),
 u('DA6', '&&K^D_{A2}=', '&&K^D_{A2}=', ',\\ea'), u('DB6', '&&K^D_{B2}=', '&&K^D_{B2}=', ',\\ea'), u('DD6', '&&K^D_{D2}=', '&&K^D_{D2}=', E), u('r6', 'corresponds to \\ba\\nl r_{1,2}', '\\pm', '\\to'), u('ED6', '\\label{ED6}', 'E^2=', E)]
RULES = {'hep-th/0511253': R1, 'hep-th/0605157': R2}
