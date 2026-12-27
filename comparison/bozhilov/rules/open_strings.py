"""Rules for hep-th/0111103 and hep-th/0312093: the open string on a D-brane in external fields, written with single spaces (FLAT). Most formulas are in both papers. Tensors (einstein.py): b_MN = B'_MN,
gI = the inverse metric, gB_MN = (g^{-1}B')^M_N, Bg_MN = (B'g^{-1})_M^N, Xm_{M n} = d_n X^M, Dx_M = (d_0 - lambda^1 d_1) X^M, Fp, Fm (Fq, Fr) = the first (second) derivatives of X_+, X_-, Ll_L = lambda^L,
Mm, Mi = the matrix M and its inverse, Aj = A, AB = A - B', Dl = Delta, GM, GD, HA = Gamma^M, Gamma^Delta, H^A, Kj, Sj, Rj, Mj, Nj (Kl, Sl, Rl, Ml, Nl) = K, S, R, M, N for J_1 (J_2), dKj .. their derivatives.
A product of matrices is written with indices. The mode k: ep = the exponential, ii = i."""
import re
from rules.strings_d import RULES as Q, flat
FLAT = True
E = '.\\ea'
I = ['M', 'N', 'L', 'K', 'S']; W = I + ['\\mu', '\\nu', '\\rho']
def two(p, q): return [(p % (i, j), q % (i, j)) for i in W for j in W]
D01 = '(\\p_0 - \\la^1\\p_1)'
MA = [('~\\left\\{\\left[g+(\\mathcal{A}-B\')\\right]g^{-1} \\left[g-(\\mathcal{A}-B\')\\right]\\right\\}_{MN}', '(g_{MK}+\\AB_{MK})\\gI_{KL}(g_{LN}-\\AB_{LN})'),
      ('~\\left\\{2g - \\left[g+(\\mathcal{A}-B\')\\right]\\mathcal{M}^{-1} \\left[g-(\\mathcal{A}-B\')\\right] \\right\\}_{MN}', '2g_{MN}-(g_{MK}+\\AB_{MK})\\Mi_{KL}(g_{LN}-\\AB_{LN})'),
      ('~\\left(\\mathcal{M}g^{-1} \\mathcal{M}\\right)_{MN}', '\\Mm_{MK}\\gI_{KL}\\Mm_{LN}'), ('~\\left[\\mathcal{M}g^{-1}(\\mathcal{A}-B\')\\right]_{MN}', '\\Mm_{MK}\\gI_{KL}\\AB_{LN}'),
      ('~\\left(\\mathcal{M}g^{-1} \\Gamma_Lg^{-1}\\mathcal{M}\\right)_{MN}', '\\Mm_{MK}\\gI_{KS}(\\Gl_{LSN}\\gI_{NK})\\Mm_{KN}'),
      ('~\\left(\\mathcal{M}g^{-1}\\right)_{M}{}^{K}', '\\Mm_{MS}\\gI_{SK}'), ('~\\left(\\mathcal{M}^{-1}\\right)^{MN}', '\\Mi_{MN}'), ('~\\mathcal{M}_{', '\\Mm_{'), ('~\\mathcal{A}_{', '\\Aj_{'), ('?\\Delta_{', '\\Dl_{'),
      ('~\\Gamma^{\\mathcal{M}}_{L,', '\\GM_{L'), ('~\\Gamma^{\\Delta}_{L,', '\\GD_{L'), ('~H^{\\mathcal{A}}_{', '\\HA_{')]
T = [('?\\biggl', ''), ('?\\biggr', ''), ('~\\left.\\right.', ''), ('~\\right.\\\\ \\nl &&+\\left.', '+'), ('~\\right.\\\\ \\nl &&-\\left.', '-'), ('~\\right.\\\\ \\nl &&\\left.', ''), ('~\\\\ \\nl &+&', '+'), ('~\\\\ \\nl &-&', '-'), ('~\\\\ \\nl', ''), ('?\\nl', ''), ('?&&', ''), ('?\\h', '')] + \
    [(a, b) for p, q in (('~\\left(g^{-1}B\'\\right)^{%s}{}_{%s}(q^a)', '\\gB_{%s%s}'), ('~\\left(g^{-1}B\'\\right)^{%s}{}_{%s}', '\\gB_{%s%s}'), ('~\\left(B\'g^{-1}\\right)_{%s}{}^{%s}', '\\Bg_{%s%s}'), ('~g^{%s%s}', '\\gI_{%s%s}')) for a, b in two(p, q)] + \
    [('~\\left(g-B\'g^{-1}B\'\\right)_{MN}', '(g_{MN}-\\b_{MK}\\gI_{KL}\\b_{LN})'), ('?B\'_{', '\\b_{'), ('?\\Gamma_{L,', '\\Gl_{L'), ('?\\Gamma_{L_1,', '\\Gl_{L'), ('?H_{', '\\Hh_{'), ('?\\la^L', '\\Ll_{L}')] + \
    [x for i in I + ['\\nu'] for x in (('~' + D01 + 'X^' + i, '\\Dx_{%s}' % i), ('~\\p_0 X^' + i, '\\Xm_{%s0}' % i), ('~\\p_1 X^' + i, '\\Xm_{%s1}' % i), ('~\\p_n X^' + i, '\\Xm_{%sn}' % i), ('~\\p X^' + i, '\\Xm_{%s1}' % i), ('~P_' + i, '\\Pm_{%s}' % i))] + \
    [('~\\gamma^{%s}' % i, '\\gam_{%s}' % i) for i in ('0n', '1n', '00', '01', '11')] + [('~\\sqrt{-\\gamma}', '\\sg '), ('?\\delta^M_S', '\\Dt_{MS}'), ('?\\delta^N_K', '\\Dt_{NK}')]
FD = [x for i in 'MN' for s, c, d in (('+', 'p', 'q'), ('-', 'm', 'r')) for x in (('~\\frac{dF^%s_%s}{dw_%s}' % (i, s, s), '\\F%s_{%s}' % (c, i)), ('~\\frac{d X_%s^%s}{d v_%s^\\la}' % (s, i, s), '\\F%s_{%s}' % (c, i)), ('~\\frac{d^2X_%s^%s}{d(v_%s^\\la)^2}' % (s, i, s), '\\F%s_{%s}' % (d, i)))]
def r(name, after, start, end, *more, v=''): return (name, after, start, end, flat(list(more)) + FD + MA + T + [('#ein', v)])
def ind(name, vals, *a): return [r(name + '_' + v, *a, v=v) for v in vals.split()]
# scalars: the examples and the modes
S = [('~\\p_r g_{%s}' % i, '\\dg%s ' % j) for i, j in (('00', 'z'), ('0r', 'm'), ('rr', 'r'), ('0\\alpha', 'q'), ('r\\alpha', 's'), ('11', 'o'))] + [('~\\p_r B_{0\\alpha}', '\\dBq ')] + [('~g_{%s}' % i, '\\g%s ' % j) for i, j in (('00', 'z'), ('0r', 'm'), ('rr', 'r'), ('r\\alpha', 's'), ('11', 'o'))] + \
    [('~\\p_0 X^0', '\\xa '), ('~\\p_1 X^0', '\\xb '), ('~\\p_0 r', '\\ra '), ('~\\p_1 r', '\\rb '), ('~\\nl', ''), ('?&&', ''), ('~\\\\', '')]
def k(name, after, start, end, *more): return (name, after, start, end, flat(list(more)) + S)
def e(name, start, end): return k(name, 'reduce to the system of equations', start, end)
S2B, S3B = 'g_{rr}=\\left(2g_{0r}-', '/\\p_r g_{r\\alpha}'
F2, F3 = 'the following non-chiral ones:', '\\frac{\\p_r g_{00}}{g_{00}}= \\frac{\\p_r g_{0r}}{g_{0r}}'
EXA = [('d1', 'system of equations \\ba\\nl', '&&', '=0,'), ('d2', '\\p_r g_{rr} [(\\p_0 r)^2 - (\\p_1 r)^2]=0,', '&&', '=0,'), ('d3', '+\\p_r g_{r\\alpha}[(\\p_0 r)^2-(\\p_1 r)^2]=0', '&&', '=0,'), ('d4', '\\p_r g_{0r}[(\\p_0 r)^2 - (\\p_1 r)^2]=0', '&&', '=0,'), ('d5', '2g_{0r}(\\p_0 X^0\\p_0 r+\\p_1 X^0\\p_1 r)=0', '&&', '=0.')]
def sgn(s): return [('\\pm', s)]
PH = [('~e^{-ik\\left(\\tau - \\frac{\\gamma^{01}}{\\gamma^{11}}\\s\\right)}', '\\ep '), ('~e^{-ik\\tau}', '\\ep '), ('~\\sum_{k\\ne 0}', ''), ('?\\delta^\\mu_\\nu', '\\Dt_{\\mu\\nu}'), ('~a^\\nu_{0}', '\\Az_{\\nu}'), ('~a^\\nu_{k}', '\\Ak_{\\nu}'), ('~b^a_k', '\\Bs '), ('~a^M_{0}', '\\Aq '), ('~b^M_{0}', '\\Bq '),
      ('~a^M_{k}', '\\Ar '), ('~b^M_{k}', '\\Br '), ('~a_k^0', '\\Ar '), ('?ia', '\\ii a'), ('?[i\\', '[\\ii \\'), ('?i\\Dt', '\\ii \\Dt'), ('?i\\Ar', '\\ii \\Ar'), ('~\\frac{k\\s}{\\gamma^{11}\\sqrt{-\\gamma}}', 'k\\Si \\s'), ('?\\Sigma', '\\Si '), ('?\\s ', '\\ss '), ('?\\s\\', '\\ss \\'), ('?\\s)', '\\ss )'), ('?\\s}', '\\ss }'), ('?\\tau', '\\ta '), ('~=', '')]
def md(name, after, start, end, *more): return (name, after, start, end, flat(list(more)) + PH + T + [('#ein', 'mu=0')])
def mdi(name, vals, after, start, end): return [(name + '_' + v, after, start, end, flat(PH) + T + [('#ein', v)]) for v in vals.split()]
def uv(n, lab, ss): return [k(n + s, *lab, ('\\pm', '+' if s == 'p' else '-'), ('~\\sqrt{-\\gamma}', '\\sg '), ('~\\gamma^{00}', '\\gaa '), ('~\\gamma^{01}', '\\gab '), ('~\\gamma^{11}', '\\gbb '), ('\\xi^0', '\\xz '), ('\\xi^1', '\\xo ')) for s in ss]
def con(a): return r('con' + a, '\\label{con1}', '\\label{con1}', '=0', ('\\gamma^{kl}', '\\gam_{%s%s}' % (a, a)), ('\\gamma^{km}', '\\gam_{%sm}' % a), ('\\gamma^{ln}', '\\gam_{%sn}' % a), ('\\gamma^{mn}', '\\gam_{mn}'), ('\\p_m X^M', '\\Xm_{Mm}'), ('\\left(X\\right)', ''))
EM = [('\\p_m\\left( \\sqrt{-\\gamma}\\gamma^{mn} \\p_n X^K\\right)', '\\Dd_{K}'), ('\\gamma^{mn}\\Gamma^{K}_{MN}\\p_m X^M', '\\gam_{mn}\\Gu_{KMN}\\Xm_{Mm}')]
MO, NO, PB, AC = 'and satisfy the following Poisson brackets', '\\left\\{N_{J_1 S_1}(\\s_1), N_{J_2 S_2}(\\s_2)\\right\\}', '\\label{pba}', 'act on $P_M$ and $\\p X^M$ as follows'
KS = [('~K^{S_1 N}_{J_1}', '\\Kj_{MN}'), ('~K^{S_2 N}_{J_2}', '\\Kl_{KN}'), ('~S^{S_2}_{J_2 N}', '\\Sl_{KN}'), ('~S^{S_1}_{J_1 N}', '\\Sj_{MN}'), ('~S^{N}_{J_1 S_1}', '\\Sj_{NM}'), ('~S^{N}_{J_2 S_2}', '\\Sl_{NK}'), ('~R_{J_2 S_2 N}', '\\Rl_{KN}'), ('~R_{J_1 S_1 N}', '\\Rj_{MN}')]
KJ = [('~\\p_%s %s' % (i, p), '\\d%s_{%s%s}' % (q, i, j)) for i in 'MN' for p, q, j in (('K^{SN}_J', 'Kj', 'SN'), ('K^{SM}_J', 'Kj', 'SM'), ('S^S_{JN}', 'Sj', 'SN'), ('S^S_{JM}', 'Sj', 'SM'), ('R_{JSN}', 'Rj', 'SN'), ('R_{JSM}', 'Rj', 'SM'), ('S^N_{JS}', 'Sj', 'NS'), ('S^{M}_{JS}', 'Sj', 'MS'))] + \
     [('~K_J^{SK}(g,\\p g)', '\\Kj_{SK}'), ('~S_{JK}^S(g,\\p g,B\',\\p B\')', '\\Sj_{SK}'), ('~R_{JSK}(g,\\p g,B\',\\p B\')', '\\Rj_{SK}'), ('~K^{SN}_J', '\\Kj_{SN}'), ('~K^{SM}_{J}', '\\Kj_{SM}'), ('~S^S_{JN}', '\\Sj_{SN}'), ('~S^S_{JM}', '\\Sj_{SM}'), ('~S^M_{JS}', '\\Sj_{MS}'), ('~S^{M}_{JS}', '\\Sj_{MS}'), ('~R_{JSM}', '\\Rj_{SM}'), ('~(\\s_2)', '')]
def br(name, l, end1, v):
    a = '\\left\\{%s(\\s_1),%s(\\s_2)\\right\\}=' % l; return [r(name + 'd', a, a, ' \\p\\delta', *KJ, v=v), r(name + 'c', a, '\\p\\delta(\\s_1-\\s_2)', end1, *KJ, v=v)]
RULES = {}
def common(p):
    b = p == 'hep-th/0312093'
    return [*ind('em', 'L0 L1', '\\label{em}', '&&', '\\\\ \\nl &&=', *EM), *ind('er', 'L0 L1', '\\label{em}', '&&= ', ', \\ea', ('\\varepsilon^{mn}\\p_m X^M', '\\eps_{mn}\\Xm_{Mm}')), con('0'), con('1'),
     *uv('u', ('F^M_\\pm(u_\\pm)', 'u_\\pm=', ',\\ea'), 'pm'), *uv('v', ('F^M_\\pm(v_\\pm)', 'v_\\pm=', ',\\ea'), 'pm'), *ind('nc', 'L0 L1', '\\label{ncsc}', '\\label{ncsc}', '=0'),
     *[k(*x) for x in EXA], k('s1c', F2, '\\p_r g_{00}}=', ',\\h'), k('s1x', F2, '\\p_0X^0=', ',\\h'), k('s1l', F2, '\\p_1 r,\\h', '='), k('s1r', F2, '\\p_0 X^0 \\p_0 r=', ';'),
     k('s2a', F2, '\\frac{\\p_r g_{r\\alpha}}{\\p_r g_{0\\alpha}}=', ',\\h'), k('s2b', F2, '\\h \\p_r g_{rr}=', ',\\h'), k('s2c', F2, '\\h g_{rr}=', ',\\\\'), k('s2x', S2B, '\\p_r g_{00}\\p_0 X^0=', ',\\h'), k('s2l', S2B, '\\p_0 r,\\h', '='), k('s2r', S2B, '\\p_0 X^0 \\p_1 r=', ';'),
     k('s3a', F3, '&&-', '/', ('\\left[', '-('), ('\\right]', ')')), k('s3b', S3B, '=-', '/', ('\\p_r g_{00}(', '-\\p_r g_{00}(')), k('s3c', S3B, '&&=\\p_r', '/', ('g_{00}\\left[', '\\p_r g_{00}[')), k('s3d', S3B, '/\\p_r g_{rr}\\\\ \\nl &&=', '.'),
     k('f', 'f(g,\\p g)=\\left(', '=', ',\\'), k('h', 'f(g,\\p g)=\\left(', 'h(g,\\p g)=', E),
     *[k('c%s%s' % (n, s), 'equalities are fulfilled', x, y, ('?f(g,\\p g)', '\\ff '), ('?h(g,\\p g)', '\\hh '), ('(\\p_0\\pm\\p_1)r', '(\\ra %s\\rb )' % c)) for n, x, y in (('f', 'X^0=', ',\\h'), ('h', 'X^1=', '.')) for s, c in (('p', '+'), ('m', '-'))],
     *ind('gm', 'M0 M1', '\\label{gm}', 'P_M =', ',\\ea', ('\\left(\\sqrt', '(\\sqrt'), ('\\right)', ')')), *ind('bc', 'M0 M3', '\\label{mbcs}', '\\left[', '\\right]'),
     r('I0', 'Using the manifest expression (\\ref{gm}) for the momenta', 'I_0\\equiv', ',\\\\'), r('I1', 'Using the manifest expression (\\ref{gm}) for the momenta', 'I_1\\equiv', '='), r('I1b', 'I_1\\equiv', '= ', ',\\\\'), *ind('IL', 'L0 L1', 'Using the manifest expression (\\ref{gm}) for the momenta', 'I_L\\equiv', '.\\ea'),
     r('IJ', 'I_J \\equiv', '\\equiv', ',\\ea', *KJ), *ind('MJ', 'S0 S1', 'They are given by', '=', ',\\h', *KJ), *ind('NJ', 'S0 S1', 'They are given by', 'N_{JS} =', ',\\ea', *KJ),
     *[r('MM' + v, MO, '\\biggl[', '(\\s_1)', *KS, v=v) for v in ('M0K1', 'M1K2')], *[r('NN' + v, NO, '\\biggl[', '(\\s_1)', *KS, v=v) for v in ('M0K1', 'M1K2')], *[r('MN' + v, '\\left\\{M^{S_1}_{J_1}(\\s_1), N_{J_2 S_2}(\\s_2)\\right\\}', '\\biggl[', '(\\s_1)', *KS, v=v) for v in ('M0K1', 'M1K2')],
     *br('AP', ('M^{S}_{J}', ' P_M'), '\\delta(\\s_1-\\s_2),', 'S0M1'), *br('BP', ('N_{JS}', ' P_M'), '\\delta(\\s_1-\\s_2),', 'S0M1'), *br('AX', ('M^{S}_{J}', '\\p X^M'), '\\delta(\\s_1-\\s_2),', 'S0M1'), *br('BX', ('N_{JS}', '\\p X^M'), '\\delta(\\s_1-\\s_2)', 'S0M1'),
     r('IM', 'can be expressed in terms of $M^S_J$ and $N_{JS}$ as', 'I_J =', E, ('M^K_J', '\\Mj_{K}'), ('N_{JK}', '\\Nj_{K}')),
     *ind('Mz', 'M0 M1', 'For the gauge generators $I_n$', 'M^M_0=', ',\\\\'), *ind('Nz', 'M0 M1', 'For the gauge generators $I_n$', 'N_{0M}=', ';\\\\')]

P3 = 'Then the Euler-Lagrange equations and the {\\it independent} constraints'
B0 = {x[0]: x for x in flat(Q['hep-th/0103154'])}
def old(name, after, start, end): return (name, after, start, end, B0[name][4])
RULES['hep-th/0111103'] = common('hep-th/0111103') + [
  *[old('Brem_K' + i, P3, '\\ba\\nl', ' = 0,\\ea') for i in '01'], ('t1', '\\label{tc1\'}', '\\label{tc1\'}', ' = 0', B0['t1'][4]), ('t2', '\\label{tc2}', '\\label{tc2}', ' = 0', B0['t2'][4]),
  *[old('Bcm_mu' + i, '\\label{cmB}', '\\label{cmB}', ' = B^') for i in '03'], *ind('Bell', 'a1 a2', '\\label{emaB}', '&&', ' = 4', ('\\left(h_{ab}\\dot{y}^b\\right)^{.}', '\\dhy '), ('\\left(\\p_a h_{bc}\\right)', '\\dh_{abc}'), ('\\p_a V^{\\pm}_B', '\\dU_{a}'), ('\\dot{y}^b', '\\Yd_{b}'), ('\\dot{y}^c', '\\Yd_{c}')), *[old('Belr_a' + i, '\\label{emaB}', ' = ', ',\\\\') for i in '12'],
  old('Bc2a', '\\label{emaB}', '\\nl &&', ' =0'), *[old('h_a%sb%s' % (i, j), '\\label{emaB}', 'h_{ab}\\equiv', ', \\\\') for i, j in ('11', '12', '22')], old('BV', '\\label{emaB}', 'V^{\\pm}_B\\equiv', ',\\\\'), *[old('BA_a' + i, '\\label{emaB}', 'B^{\\pm}_a \\equiv', E) for i in '12'],
  ('sep', 'the equations (\\ref{emaB}) can be further transformed into', '\\ba\\nl', ' = 0\\ea', [('\\left(\\left(h_{aa}\\dot{y}^a\\right)^2\\right)^{.}', '\\dhh '), ('\\p_a\\left(h_{aa} V^{\\pm}_B\\right)', '\\dhV '), ('\\sum_{b\\ne a}', ''), ('\\p_a\\left(\\frac{h_{aa}}{h_{bb}}\\right)', '\\dgk '), ('4\\p_{[a}B^{\\pm}_{b]}', '\\cu '), ('\\dot{y}^a', '\\ya '), ('\\dot{y}^b', '\\yb ')]),
  *[r('sb' + s + '_' + v, '\\label{bisbcs}', '\\left[', '\\right]_', ('\\pm B', c + 'B'), ('\\frac{dF^\\nu_\\pm}{dw_\\pm}', '\\Fp_{\\nu}'), v=v) for s, c in (('p', '+'), ('m', '-')) for v in ('M0', 'M3')],
  *mdi('tz', 'mu0 mu3 mu4', 'X^\\mu(\\tau,\\s)&=&q^\\mu +', 'q^\\mu +', '\\\\'), *mdi('tk', 'mu0 mu3 mu4', 'X^\\mu(\\tau,\\s)&=&q^\\mu +', '+\\sum_{k\\ne 0}', ',\\\\'), md('ta', 'X^\\mu(\\tau,\\s)&=&q^\\mu +', 'q^a +', ',\\ea')]
RULES['hep-th/0312093'] = common('hep-th/0312093') + [
  md('fz', '\\label{ncsfr}', 'q^M +', '\\\\'), md('fk', '\\label{ncsfr}', '&&+', ',\\ea'), md('xz', 'can be expanded as', 'q^M_\\pm +', '+ i\\sum', ('\\alpha^M_{0\\pm}', '\\Aq '), ('_\\pm', '')), md('xk', 'can be expanded as', '+ i\\sum_{k\\ne 0}', 'e^{', ('\\alpha^M_{k\\pm}', '\\Ar '), ('\\frac', 'i\\frac'), ('i\\frac', '\\ii \\frac')),
  k('sgp', '\\label{ncsr}', '\\Sigma_\\pm\\equiv', '\\ea', ('\\pm', '+'), ('~\\sqrt{-\\gamma}', '\\sg '), ('~\\gamma^{01}', '\\gab '), ('~\\gamma^{11}', '\\gbb ')), k('sgm', '\\label{ncsr}', '\\Sigma_\\pm\\equiv', '\\ea', ('\\pm', '-'), ('~\\sqrt{-\\gamma}', '\\sg '), ('~\\gamma^{01}', '\\gab '), ('~\\gamma^{11}', '\\gbb ')),
  *mdi('tz', 'mu0 mu3 mu4', '\\Sigma)=q^\\mu', 'q^\\mu +', '\\\\'), *mdi('tk', 'mu0 mu3 mu4', '\\Sigma)=q^\\mu', '&&+\\sum_{k\\ne 0}', ',\\\\'), md('ta', '\\Sigma)=q^\\mu', 'q^a +', ',\\ea'), k('bB', '\\label{bs}', '&&B_{0\\alpha}(r)=', ',\\ea', ('\\pm', '+'), ('(r)', '')), k('ba', '\\nl &&ds^2 = g(r)\\left[', '\\left[', '(dx^0)^2'),
  md('g0', '&&X^0(\\tau,\\sigma)=', 'q^0 +', ',\\\\', ('i\\sum', '\\ii \\sum')), md('g1', '&&X^0(\\tau,\\sigma)=', 'q^r \\pm', E),
  *ind('hz', 'M0 M1', '\\la^0 I_0 + \\la^1 I_1.\\ea', 'X^M =', E), *ind('sM', 'M0 M1', '\\label{sM}', 'P_M =', E), r('c0x', '\\label{c0x}', 'I_0 =', ',\\\\ \\label'), r('c1x', '\\label{c1x}', 'I_1 =', E), r('ll', '\\label{ll}', '&=&\\frac', E, ('{1}{4\\la^0}', '\\frac{1}{4\\la^0}')),
  *ind('eg', 'L0 L1', 'based on (\\ref{ll}), are', '&&', '=0.', ('(\\p_0 - \\la^1\\p_1)(\\p_0 - \\la^1\\p_1)X^N', '\\Dq_{N}'), ('\\p_1^2 X^N', '\\Xq_{N}')),
  k('vlp', 'v^\\la_\\pm = ', '\\pm = ', ' .', ('\\pm', '+'), ('\\tau', '0'), ('\\s}', '1}'), ('\\la^0', '\\lz '), ('\\la^1', '\\lo ')), k('vlm', 'v^\\la_\\pm = ', '\\pm = ', ' .', ('\\pm', '-'), ('\\tau', '0'), ('\\s}', '1}'), ('\\la^0', '\\lz '), ('\\la^1', '\\lo ')),
  *ind('hd', 'M0 M1', '+ \\la^L I_L.\\ea', '&=&', ',\\ea'), *ind('Mi', 'M0N0 M0N1 M1N2', '\\label{dg}', '\\equiv', E), *ind('PN', 'M0 M1', '\\label{sMN}', 'P_M =', ',\\ea'), *ind('A', 'M0N3 M3N0 M1N2', '\\label{db}', '\\equiv', E),
  r('c0N', '\\label{c0xN}', 'I_0 =', ',\\\\ \\label'), r('c1N', '\\label{c1xN}', 'I_1 =', ', \\\\'),
  r('cLN', '\\label{cLxN}', 'I_L =', ',\\ea', ('\\left(\\mathcal{M}g^{-1} \\Gamma_Lg^{-1}\\mathcal{M}\\right)_{MN}', '(\\Mm_{MK}\\gI_{KS}(\\Gl_{LSK}(\\gI_{KM}\\Mm_{MN})))'), ('\\left\\{\\mathcal{M}g^{-1}\\left[\\Gamma_Lg^{-1} (\\mathcal{A}-B\') -\\frac{1}{2}H_L\\right]\\right\\}_{MN}', '(\\Mm_{MK}\\gI_{KS}(\\Gl_{LSK}(\\gI_{KM}\\AB_{MN}) -\\frac{1}{2}\\Hh_{LSN}))'),
    ('\\left\\{(\\mathcal{A}-B\')g^{-1}\\left[\\Gamma_Lg^{-1}(\\mathcal{A}-B\') -H_L\\right] + \\Gamma_L\\right\\}_{MN}', '(\\AB_{MK}\\gI_{KS}(\\Gl_{LSK}(\\gI_{KM}\\AB_{MN}) -\\Hh_{LSN})+\\Gl_{LMN})'), v='L1'),
  r('llN', '\\label{llN}', '\\nl &=&', ',\\ea'), r('Dl', '\\Delta_{MN}\\equiv', '\\equiv', E, v='M0N1'),
  *ind('en', 'L0 L1', '\\label{emlgN}', '&&', '=0,', ('(\\p_0 - \\la^1\\p_1)(\\p_0 - \\la^1\\p_1)X^N', '\\Dq_{N}'), ('\\p_1^2 X^N', '\\Xq_{N}')), *ind('nn', 'L0 L1', '\\label{ncscN}', '&&', '=0.')]
