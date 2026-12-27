"""Rules for hep-th/0008006: strings in backgrounds with Killing vectors. The upper signs are taken; the lower ones are T -> -T. Tensors (einstein.py): Cp_mu = C^mu_+,
Am_mu = A^+_mu, Yd, Yq = the tau-derivatives of y, Zp = z', gi = k^{mu nu}, Gl_KMN = Gamma_{K,MN}, Gu_KMN = Gamma^K_{MN}, Dx = (d_0 - lambda^1 d_1) X, Dq the same twice, Xs, Xq = the
sigma-derivatives of X, Pa, Pb = the two total derivatives in the first equation, Kk_mu a = A^mu_a; lz, la_1 = lambda^0, lambda^1; dla = d_1 ln lambda^0; the first index of dh, dV, dgk is that of the derivative."""
E = '.\\ea'; C = ',\\ea'
IX = ['\\mu', '\\nu', '\\lambda', 'M', 'N', 'K', 'L', 'a', 'b', 'c']
G = [('?\\left.\\right.', ''), ('?\\p_0\\left[ \\frac{1}{2\\lambda^0}\\left(\\p_0-\\lambda^1\\p_1\\right)\nX^K\\right]', '\\Pa_{K}'), ('?\\p_1\\left[ \\frac{\\lambda^1}{2\\lambda^0}\n\\left(\\p_0-\\lambda^1\\p_1\\right)X^K\\right]', '\\Pb_{K}'), ('?\\left(\\p_1\\ln\\lambda^0\\right)', '\\dla '),
     ('~\\left(X\\right)', ''), ('~\\left(\\p_0-\\lambda^1\\p_1\\right)\\left(\\p_0-\\lambda^1\\p_1\\right)X^K', '\\Dq_{K}')] + \
    [x for i in IX for x in (('~\\left(\\p_0-\\lambda^1\\p_1\\right)X^' + i, '\\Dx_{%s}' % i), ('~\\p_1^2X^' + i, '\\Xq_{%s}' % i), ('~\\p_1X^' + i, '\\Xs_{%s}' % i), ('~C^{%s}_{\\pm}' % i, '\\Cp_{%s}' % i), ('~A^{\\pm}_{%s}' % i, '\\Am_{%s}' % i),
     ('~\\ddot{y}^' + i, '\\Yq_{%s}' % i), ('~\\dot{y}^' + i, '\\Yd_{%s}' % i), ('~\\dot{y}^{%s}' % i, '\\Yd_{%s}' % i), ("~z'^" + i, '\\Zp_{%s}' % i), ('~\\Gamma_{K,%sN}' % i, '\\Gl_{K%s N}' % i))] + \
    [('~\\Gamma^{K}_{MN}', '\\Gu_{KMN}'), ('~(y^a)', ''), ('~(z^a)', ''), ('?k^{\\mu\\nu}', '\\gi_{\\mu\\nu}'), ('?k_0^{\\mu\\nu}', '\\gi_{\\mu\\nu}'), ('?\\pm', '+'), ('?\\mp', '-'), ('?\\nl', ''), ('?\\h', ''), ('?\\\\', ''), ('?\\ ', '')]
def r(name, after, start, end, *more, v=''): return (name, after, start, end, list(more) + G + [('#ein', v)])
def ind(name, vals, *a): return [r(name + '_' + v.replace('=', ''), *a, v=v) for v in vals.split()]
HYP = ('?\\mbox{\\scriptsize{2}}F_{1}', '{}_2F_1'); LN = [('\\ln\\left|', '\\frac{1}{2}\\log(('), ('\\right|', ')^2)')]
def k(name, after, start, end, *more): return (name, after, start, end, list(more) + [('?\\Biggl', ''), ('?\\Biggr', ''), HYP, ('?A_1^{\\pm}', '\\Aa '), ('?A_2^{\\pm}', '\\Ab '), ('?A_3^{\\pm}', '\\Ac '), ('?C^3_{\\pm}', '\\Cc '), ('?C^1_{\\pm}', '\\Ca '), ('?C^2_{\\pm}', '\\Cb '), ('?\\lambda^0', '\\lz '), ('?q_M', '\\qm '), ('?\\pm', '+'), ('?\\nl', ''), ('?\\\\', ''), ('?&-&', '-'), ('?C^2t', '\\Cq t'), ('?A^2t', '\\Aq t')])
RULES = {'hep-th/0008006': [
 r('gam', '\\ba\\nl \\gamma^{mn}=', '\\lambda^1&', '\\end{array}'), r('L', 'and obtain\n\\ba\\nl {\\cal L}=', '{\\cal L}=', E),
 *ind('em', 'K0 K1', 'Lagrangian\ndensity are', '\\ba\\nl', '= \\\\ \\nl 2'), *ind('er', 'K0 K1', 'Lagrangian\ndensity are', 'X^N = \\\\ \\nl', ',\\\\\n\\label{c1}'),
 r('c1l', '\\label{c1}', '\\label{c1}', '='), r('c1r', '\\label{c1}', '=\n', ',\\\\'), r('c2', '\\label{c2}', '\\label{c2}', '=0'),
 *ind('ell', 'K0 K1', '\\label{ele}', '\\label{ele}', '\\\\ \\nl ='), *ind('elr', 'K0 K1', '\\label{ele}', '\\\\ \\nl =', E),
 r('t1', '(the dot is used for', '\\ba\\nl', ' = 0'), r('t2', '(the dot is used for', '= 0,\\\\ \\nl', ' = 0'), r('tc2', '\\label{tc2}', '\\label{tc2}', '= 0'), r('Lt', 'L^{red}(\\tau)\\propto', '\\propto', E),
 r('s1', "($'$ is used for", '&&', '=0', ('&&+', '+')), r('s2', "($'$ is used for", '=0,\\\\ \\nl\n&&', '=0'), r('sc2', "\\label{sc2'}", "\\label{sc2'}", '=0'), r('Ls', 'L^{red}(\\sigma)\\propto', '\\propto', '\\ea'),
 *ind('le', 'K0 K1', '\\label{le}', '\\label{le}', '= 0'), *ind('fi', 'mu0 mu3 mu4', '\\label{fi}', '\\label{fi}', '= A^'),
 *ind('emal', 'a1 a2', '\\label{ema}', '\\label{ema}', ' = 4', ('\\frac{d}{d\\tau}\\left(h_{ab}\\dot{y}^b\\right)', '\\dhy '), ('\\left(\\p_a h_{bc}\\right)', '\\dh_{abc}'), ('\\p_a V', '\\dU_{a}')), *ind('emar', 'a1 a2', '\\label{ema}', ' = ', '\\ea', ('4\\p_{[a}\n\\left(g_{b]\\mu}k^{\\mu\\nu}A^{\\pm}_{\\nu}\\right)', '2(\\dAe_{ab}-\\dAe_{ba})')),
 r('c2a', '\\label{c2a}', '\\label{c2a}', '=0', ('V', '\\Vv ')), *ind('h', 'a1b1 a1b2 a2b2', '\\ba\\nl h_{ab}\\equiv', '\\equiv', ',\\h'), r('V', '\\ba\\nl h_{ab}\\equiv', 'V\\equiv', ',\\ea'),
 *ind('h2', 'a1b1 a1b2', '$y^s$)', 'h_{ab}=', ',\\ea', *[(p, q) for p, q in (('g_{aq}', '\\g_{a0}'), ('g_{qb}', '\\g_{0b}'), ('g_{as}', '\\g_{a3}'), ('g_{sb}', '\\g_{3b}'), ('g_{qq}', '\\g_{00}'), ('g_{ss}', '\\g_{33}'), ('g_{qs}', '\\g_{03}'))]),
 *[('emat_a%d' % i, '\\label{emat}', '\\label{emat}', '= 0', [('\\frac{d}{d\\tau}\\left(h_{aa}\\dot{y}^a\\right)^2', '\\dhh '), ('\\p_a\\left(h_{aa} V\\right)', '\\dhV '), ('\\sum_{b\\ne a}', ''), ('\\p_a\\left(\\frac{h_{aa}}{h_{bb}}\\right)', '\\dgk '), ('4\\p_{[a}A^{\\pm}_{b]}', '\\cu '), ('\\dot{y}^a', '\\ya '), ('\\dot{y}^b', '\\yb '), ('?\\\\ \\nl', '')]) for i in (1,)],
 *ind('X', 'mu0 mu3 mu4', '\\label{esec}', '\\int_{X_0^A}^{X^A}', 'd u', ('g^0_{\\nu A}', 'g_{\\nu 1}'), ('-\\frac{h^0_{AA}}{V^0}', '-\\frac{h_{11}}{\\Vv }')), r('tau', '\\tau\\left(X^A\\right)=', '\\int_{X_0^A}^{X^A}', 'd u', ('-\\frac{h^0_{AA}}{V^0}', '-\\frac{h_{11}}{\\Vv }')),
 k('I', 'I^M (t)\\equiv', 'd u ', ',\\h', ('V', '\\Vv ')), k('I0', 'When $T=0$, $I^M$ reads', 'I^M =', ',\\ea'), k('Aq', '\\ba\\nl A^2\\equiv', '\\equiv', ',\\ea'), k('J0', 'I^{0} &=&', '&=&', ',\\\\ \\nl\nI^{1,2}'), k('J12', 'I^{1,2} &=&', '&=&', ',\\\\ \\nl\nI^3', *LN), k('J3', 'I^3 &=&', '&=&', ',\\ea'), k('Cq', '\\ba\\nl C^2\\equiv', '\\equiv', '.\\ea'),
 r('kk', 'g_{MN}dy^M dy^N =', '=', E, ('dy^a', '\\Yd_{a}'), ('dy^b', '\\Yd_{b}'), ('dy^\\mu', '\\Yd_{\\mu}'), ('dy^\\nu', '\\Yd_{\\nu}'), ('A^\\mu_a', '\\Kk_{\\mu a}'), ('A^\\nu_b', '\\Kk_{\\nu b}'))]}
