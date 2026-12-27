"""Rules for hep-th/0307113 (ansatzes for tau) and hep-th/0308087 (ansatzes for sigma), written with single spaces (FLAT). The general part uses the rules of strings_b.py, with other anchors where
the papers differ (CUT). In the examples: rh = rho, tx = theta_1 or theta, a dot or a prime of x = xd, qx, Px = the script P_x, gab = gamma^{ab}, sg = sqrt(-gamma)."""
import re
from rules.strings_b import RULES as Q
FLAT = True
E = '.\\ea'
def flat(x): return re.sub(r'\s+', ' ', x) if isinstance(x, str) else type(x)(flat(y) for y in x)
B = {x[0]: flat(x) for x in Q['hep-th/0503026']}
def common(names, cut):
    out = []
    for p in names.split():
        for n in B:
            if n == p or re.fullmatch(re.escape(p) + r'_\w+', n): a = B[n]; c = cut.get(p); out.append((n, *(c[:3] if c else a[1:4]), (list(c[3]) if c and len(c) > 3 else []) + a[4]))
    return out
def ds(*l): return [('?' + a, b) for a, b in l]
X = ds(('\\sqrt{-\\lambda\\gamma}', '\\sqrt{\\la}\\sg '), ('\\sqrt{-\\gamma^{00}}', '\\sqrt{-\\gaa }'), ('\\sqrt{-\\gamma}', '\\sg '), ('\\sqrt{- \\gamma}', '\\sg '), ('\\gamma\\left(\\gamma^{11}\\right)^2', '(-\\sg^2)(\\gbb )^2')) + \
    [('~\\gamma ^{0n}\\Lambda_n^%s' % i, '\\Lv ') for i in '023567'] + [('~\\gamma^{%s}' % i, '\\g%s ' % j) for i, j in (('00', 'aa'), ('01', 'ab'), ('11', 'bb'))] + \
    ds(('\\lambda^0', '\\lz '), ('\\left( \\lambda^1 \\right)', '\\lo '), ('\\left(\\lambda^1R\\right)', '(\\lo R)'), ('\\left(2\\lz \\right)', '(2\\lz )'), ('\\lambda^1', '\\lo '), ('\\lambda', '\\la '), ('\\alpha\'', '\\al '), ('\\dot{\\rho}', '\\rd '), ('\\dot{\\theta_1}', '\\td '), ('\\dot{\\theta}_1', '\\td '), ('\\dot{t}', '\\ud '),
       ('\\theta_1^0', '\\tx '), ('\\theta_1', '\\tx '), ('\\theta(\\s)', '\\tx '), ('\\theta', '\\tx '), ('\\rho_0', '\\rh '), ('\\rho(\\s)', '\\rh '), ('\\rho', '\\rh '), ('\\psi(\\s)', '\\ps '), ('\\psi', '\\ps '), ('r[(\\s)]', 'r'), ('[r(\\s)]', '(r)'), ('r^2(\\s)', 'r^2'), ('\\Delta(r)', '\\Dr '),
       ("\\tilde{t}'", '\\qt '), ("\\tilde{\\phi}'", '\\qp '), ("t'", '\\qt '), ("\\phi'", '\\qp '), ("r'", '\\qr ')) + \
    ds(('\\int_{0}^{2\\pi}d\\s', ''), ('\\int_0^{2\\pi}d\\s', ''), ('\\int_{0}^{2\\pi}\\frac{d\\s}', '\\frac{1}'), ('\\int_0^{2\\pi}\\frac{d\\s}', '\\frac{1}'), ('\\int dt', ''), ('\\int d\\tau', ''), ('d\\rh ', ''), ('\\nl', ''), ('&&', ''), ('\\h', '')) + \
    [('~\\mathcal{P}_%s' % i, '\\P%s ' % w) for i, w in zip('0234', 'acde')] + [('?\\mathcal{P}_\\mu', '\\Pm ')] + [('~\\Lambda_%s^%s' % (m, i), '\\L%s%s ' % (w, v)) for m, w in (('0', 'z'), ('1', 'o')) for i, v in zip('023456', 'abcdef')] + [('~\\left(\\Lambda_0^%s\\right)' % i, '(\\Lz%s )' % v) for i, v in zip('0234', 'abcd')] + \
    ds(('\\pm', '+'), ('\\mp', '-'), ('\\,', ''))
def k(name, after, start, end, *more): return (name, after, start, end, flat(list(more)) + X)
P1, P2, C3 = 'For the pulsating circular string in', 'The second case considered in', 'closed string, which oscillates around'
S1, S2, S3, S4 = 'As our first example', 'As our second example', 'find {\\it new} exact string solution', 'As a final example'
T2 = 'one obtains the following exact string solutions'
ANG = ds(('\\left(\\omega\\tau+\\Lambda_1^5\\s\\right)', '(\\ua )'), ('\\left(\\pm\\omega\\tau+\\Lambda_1^6\\s\\right)', '(\\ub )'), ('\\left(\\omega\\tau+\\Lambda_1^7\\s\\right)', '(\\uc )'), ('\\left.', ''), ('\\right.', ''))
def J(name, start, end, sg):   # the upper or the lower signs
    m = ds(('\\\\ \\nl &+&', '+'), ('\\\\ \\nl &-&', '-'), ('\\\\ \\nl &\\mp&', '-' if sg > 0 else '+'), ('\\\\ \\nl &\\pm&', '+' if sg > 0 else '-'), ('=\\pm\\frac', '=\\frac' if sg > 0 else '=-\\frac'), ('=', ''))
    return k(name, 'obtains the following expressions for the other generators', start, end, *ANG, *m)
RULES = {
 'hep-th/0307113': common('em er oc00 oc11 LA G00 G01 G11 a0 a1 aeml aemr PLg PL cm U A feml femr ocs st lc0 lc1 leml lemr lcm lU lA gLA gG00 gG01 gG11 ga0 ga1 gaeml gaemr gcm mml mmr gA muc hel her h Uh Ah gocs X lUh lAh', {
   'oc00': ('\\label{oc}', '\\label{oc} ', '=0'), 'oc11': ('\\label{oc}', '\\label{oc} ', '=0')}) + [
  ('dem', '\\label{dem}', '&&', '= 0,', ds(('\\frac{d}{d\\tau}(g_{aa}\\dot{Y}^a)', '\\dgy '), ('\\p_a g_{aa}(', '\\dga ('), ('\\p_a\\mathcal{U}', '\\dUa '), ('\\sum_{b\\ne a}', ''), ('\\p_a g_{bb}', '\\dgb '), ('4\\p_{[a}\\mathcal{A}_{b]}', '2\\cu '), ('\\dot{Y}^a', '\\ya '), ('\\dot{Y}^b', '\\yb '))),
  k('p1G00', P1, 'G_{00}=', ',\\h'), k('p1G11', P1, 'G_{11}=', E), k('p1S', P1, '\\nl S=', E), k('p1E', 'The conserved energy, obtained from (\\ref{cm})', '\\sqrt{-\\gamma}\\gamma^{00}\\cosh^2\\rho =', E), k('p1Ea', 'The conserved energy, obtained from (\\ref{cm})', 'E=-2\\pi P_0=', ' = -\\sqrt'),
  k('p1t', 'The background metric (\\ref{rm1}) depends on only one coordinate', '\\int_{\\rho_0}^{\\rho}', E, ('\\frac{d\\rho}', '\\sqrt{-\\gamma^{00}}\\frac{1}')), k('p1c', 'In {\\it conformal gauge}, this solution', '\\int_{\\rho_0}^{\\rho}', E, ('\\frac{d\\rho}', '\\frac{1}')), k('p1T', '\\tau(\\rho)_{T=0}=', '\\int_{\\rho_0}^{\\rho}', E, ('\\frac{d\\rho}', '\\frac{1}')),
  k('p2G00', P2, 'G_{00}=', ',\\h'), k('p2G11', P2, 'G_{11}=', E), k('p2S', P2, '\\nl S=', E), k('p2r', 'If we fix $\\theta_1=', '\\int_{\\rho_0}^{\\rho}', E, ('\\frac{d\\rho}', '\\sqrt{-\\gamma^{00}}\\frac{1}')), k('p2t', 'If we fix $\\rho=\\rho_0', '\\int_{\\theta_1^0}^{\\theta_1}', E, ('\\frac{d\\theta_1}', '\\sqrt{-\\gamma^{00}}\\frac{1}')),
  k('p2d', 'the equations (\\ref{fia2}) reduce to', '\\tilde{d}^2=', '-d^2.\\ea'), k('p2x', 'the equations (\\ref{fia2}) reduce to', '\\dot{\\rho}^2=', '\\ge 0'), k('p2y', 'the equations (\\ref{fia2}) reduce to', '\\dot{\\theta}_1^2=', '\\ge 0', ('\\tilde{d}^2', '\\dt ')), k('p2z', 'Thus if we choose', '\\frac{D_2(\\rho)}{R^4}', '= -d^2'),
  k('p3G00', C3, 'G_{00}=', ',\\h'), k('p3G11', C3, 'G_{11}=', E), k('p3S', C3, '\\nl S=', E), k('p3E', 'The conserved energy, obtained from (\\ref{mgcm})', 'E=-2\\pi P_0=', E), k('p3t', 'is given by (\\ref{mgocs}) and (\\ref{X})', '\\tau(\\rho)=\\tau_0\\pm', ' ,\\\\', ('\\int_{\\rho_0}^{\\rho} d\\rho', '')),
  k('p3X', 'is given by (\\ref{mgocs}) and (\\ref{X})', 'X^0(\\rho)=X^0_0\\mp', E, ('\\int_{\\rho_0}^{\\rho} \\frac{d\\rho}', '-\\frac{1}')), k('p3T', 'In the {\\it tensionless limit} one obtains', '\\tau(\\rho)_{T=0}=\\tau_0\\mp', ',\\h', ('\\int_{\\rho_0}^{\\rho} d\\rho', '')), k('p3Y', 'In the {\\it tensionless limit} one obtains', 'X^0(\\rho)_{T=0}=X^0_0\\mp', E, ('\\int_{\\rho_0}^{\\rho} \\frac{d\\rho}', '-\\frac{1}'))],
 'hep-th/0308087': common('em er oc00 oc11 sLA sG00 sG01 sG11 sB01 sa0 sa1 saeml saemr PLg sPL cmla pMg pM cq Us As sfeml sfemr socs Sl slc0 slc1 sleml slemr slP slQ lUs lAs zG01 zG11 zB01 zLA za0 za1 zaeml zaemr zcm zcq mucs zel zer h Ug Ag zocs Xs aX cmcq lUg lAg X0', {
   'sLA': ('\\label{LRa}', '=', ',\\ea'), 'sG00': ('\\label{LRa}', 'G_{00}=', ',\\h'), 'sG01': ('\\label{LRa}', 'G_{01}=', ',\\\\'), 'sG11': ('\\label{LRa}', 'G_{11}=', ' ;\\ea'), 'sB01': ('\\label{LRa}', 'B_{01}=', ';\\ea'),
   'sa0': ('\\label{a0}', '&&', '=0'), 'sa1': ('\\label{a1}', '&&', '=0'), 'saeml': ('\\label{aem}', '&&', '\\\\'), 'saemr': ('\\label{aem}', '&&=', E), 'PLg': ('generalized momenta are', 'X^L)} =', '. \\ea'), 'sPL': ('For our ansatz (\\ref{sLA})', 'P_L =', E),
   'Us': ('\\label{sp}', 'U}=', E), 'As': ('\\label{gf}', '_a=', E), 'sfeml': ('\\label{fem}', '\\label{fem}', ' ='), 'sfemr': ('\\label{fem}', ' =', E), 'socs': ('\\sigma\\left(X^a\\right)=\\sigma_0', '\\int_{X_0^a}^{X^a}', 'dx'),
   'lUs': ('S_\\lambda =', '&&\\mathcal{U} =', ',\\\\ \\nl &&\\mathcal{A}'), 'lAs': ('S_\\lambda =', '&&\\mathcal{A}_a =', E),
   'zG01': ('\\label{imga}', 'G_{01}=', ',\\\\'), 'zG11': ('\\label{imga}', 'G_{11}=', ' ;\\ea'), 'zB01': ('\\label{imga}', 'B_{01}=', ';\\ea'), 'zLA': ('\\label{imga}', '\\mathcal{L}^{GA}(\\sigma) =', ';\\ea'),
   'za0': ('\\label{mga0}', '&&', '=0'), 'za1': ('\\label{mga1}', '&&', '=0'), 'zaeml': ('\\label{mgaem}', '\\label{mgaem}', '= \\\\'), 'zaemr': ('\\label{mgaem}', '\\nl =', ' .\\ea'), 'zcm': ('\\label{mgcm}', '&&', ' ='), 'mucs': ('\\label{muc}', "Z'^\\mu =", E),
   'zel': ('\\label{mgemf}', '&&', ' = '), 'zer': ('\\label{mgemf}', ' = ', ',\\\\'), 'Ug': ('\\label{mgecf}', '&&\\mathcal{U}^{\\bf{h}}=', ', \\\\'), 'Ag': ('\\label{mgecf}', '\\mathcal{A}^{\\bf{h}}_{a}=', ' .\\ea'),
   'zocs': ('\\label{mgocs}', 'd x ', E), 'Xs': ('\\label{X}', '\\int_ {X_0^a}^ {X^a} ', ' d x'), 'lUg': ('\\label{cmcq}', '\\mathcal{U}^{\\bf{h}} =', ', \\\\'), 'lAg': ('\\label{cmcq}', '\\mathcal{A}^{\\bf{h}}_{a}=', ' .\\ea'),
   'X0': ('X^\\mu(\\tau, X^a)_{T=0} = X_0^\\mu', '\\int_ {X_0^a}^ {X^a}', ' d x'),
}) + [
  ('st', '\\label{eed}', '&&', '= 0, ', ds(('\\frac{d}{d\\sigma}\\left(g_{aa}Z\'^a\\right)^2', '\\dhh '), ("\\left(g_{bb}Z'^b\\right)", '(g_{bb}\\yb )'), ('4\\p_{[a}\\mathcal{A}_{b]}g_{aa}', '2\\cu g_{aa}'), ("\\p_a\\left(g_{aa}\\mathcal{U}\\right)", '\\dhV '), ('\\sum_{b\\ne a}', ''),
    ('\\p_a\\left(\\frac{g_{aa}}{g_{bb}}\\right)', '\\dgk '), ("Z'^a", '\\ya '), ("Z'^b", '\\yb '), ('\\nl', ''), ('&&', ''))),
  ('eel', '\\label{ee1}', '&&', ' =', ds(("\\frac{d}{d\\sigma}(g_{aa}Z'^a)", '\\dgy '), ('\\frac{dg_{aa}}{dZ^a}', '\\dga '), ("Z'^a", '\\ya '))), ('eer', '\\label{ee1}', ' = ', ' ,\\\\', ds(('\\frac{d\\mathcal{U}}{dZ^a}', '\\dUa '))),
  k('q1P0', S1, 'P_0 =', ',\\h'), k('q1P2', S1, 'P_2 =', E), k('q1E', '\\label{ce1}', 'd\\s P_0 =', ', \\\\'), k('q1S', '\\label{cs1}', 'd\\s P_2 =', E), k('q1r', '\\label{ece1}', "\\rho'^2=", E, ('e^2', '\\ec ^2')), k('q1s', '\\label{esdf}', 'd\\s =', E, ('\\frac{d\\rho}', '\\frac{1}')),
  k('q1ET', 'E_{T=0}=', 'E_{T=0}=', ', \\\\'), k('q1ST', 'S_{T=0}=', 'S_{T=0}=', ', \\\\'), k('q1sT', 'd\\s_{T=0} =', 'd\\s_{T=0} =', E, ('d\\rho}', '}')),
  k('q2S', '\\label{ae2}', 'S^P=', E, ('d\\sigma', ''), ('\\left.', ''), ('\\right.', ''), ('\\\\ \\nl', '')), k('q2E', '\\label{ce2}', 'd\\s P_0 =', ', \\\\'), k('q2J', '\\label{cs2}', 'd\\s P_2 =', E), k('q2P0', 'For the case under consideration, (\\ref{mgcq})', '\\mathcal{P}_0 =', '=constant'), k('q2P2', 'For the case under consideration, (\\ref{mgcq})', '\\mathcal{P}_2 =', '=constant'),
  k('q2t', '\\label{fot}', "\\tilde{t}'=", ',\\h'), k('q2p', '\\label{fot}', "\\tilde{\\phi}'=", ',\\ea'), k('q2r', '\\label{ece2}', "r'^2=", ',\\ea', ('\\gamma\\left(\\gamma^{11}\\right)^2', '(-\\sg^2)(\\gbb )^2')), k('q2a', 'where \\ba\\nl \\alpha=', '\\alpha=', ',\\h'), k('q2b', 'where \\ba\\nl \\alpha=', '\\beta=', E),
  k('q2i', '\\nl &&\\s(r)=', '\\nl &&\\s(r)=', '\\\\', ('\\int\\frac{dr^2}', '\\frac{2r}')), k('q2as', '\\nl &&\\s(r)=', '&&= ', E), k('q2rs', '\\label{isr}', '=', E, ('\\s\\right)', '\\ss\\right)')),
  k('q2X0', '\\equiv t(\\tau,r) =', 'c_1\\tau +', ',\\\\', ('\\s(r)', '\\so '), ('\\int\\frac{dr^2}', '\\frac{2r}')), k('q2X2', '\\equiv \\phi(\\tau,r) =', '\\tau +', E, ('k^2_2', 'k_2^2'), ('\\s(r)', '\\so '), ('\\int\\frac{dr^2}', '\\frac{2r}')),
  k('q2p0', 'following from (\\ref{cmcq}): \\ba\\nl &&P_0=', 'P_0=', ',\\\\'), k('q2p2', 'following from (\\ref{cmcq}): \\ba\\nl &&P_0=', 'P_2=', E), k('q2Ei', '\\label{se2}', 'E=-', ',\\\\', ('\\frac{2\\pi}', '-\\frac{1}')), k('q2Ji', '\\label{ss2}', 'S=', E, ('\\frac{2\\pi}', '\\frac{1}'), ('\\frac{1}{2\\pi} ', '')),
  k('q3i', T2, '\\s(r)_{T=0}=', ' =\\frac', ('\\int\\frac{dr^2}', '\\frac{2r}')), k('q3s', T2, '\\mathcal{P}_2^2}} =', ',\\\\'), k('q3r', T2, 'r^2(\\s)_{T=0}=', ';\\ea', ('\\sigma^2', '\\ss ^2')),
  k('q3X0', T2, '\\equiv t(\\tau,r)_{T=0}=', ',\\\\', ('\\tau+', ''), ('\\s(r)', '\\so '), ('\\int\\frac{dr^2}', '\\frac{2r}')), k('q3X2', T2, '\\equiv \\phi(\\tau,r)_{T=0}=', ';\\ea', ('\\tau+', ''), ('\\s(r)', '\\so '), ('\\int\\frac{dr^2}', '\\frac{2r}')),
  k('q3Y0', T2, '\\equiv t(\\tau,\\s)_{T=0}=', ',\\\\', ('\\tau+\\s', '1'), ('\\int\\frac{d\\s}', '\\frac{1}')), k('q3Y2', T2, '\\equiv \\phi(\\tau,\\s)_{T=0}=', E, ('\\tau+\\s', '1'), ('\\int\\frac{d\\s}', '\\frac{1}')),
  *[('b' + n, S3, 'd\\s %s(\\s) =' % p, e, ds(("Z'^0", '\\qa '), ("Z'^3", '\\qd '), ("Z'^4", '\\qe ')) + X) for n, p, e in (('E', 'P_0', ', \\\\'), ('S1', 'P_3', ',\\\\'), ('S2', 'P_4', E))],
  *[k('c' + n, 'to rewrite $E$, $S_1$ and $S_2$ as follows', p, e, ('2\\pi\\frac', '\\frac')) for n, p, e in (('E', 'E=', ', \\\\'), ('S1', 'S_1=', ' ,\\\\'), ('S2', 'S_2=', E))],
  k('cc', 'constrained by the equality', '&&E=', E, ('2\\pi\\frac', '\\frac'), ('2\\pi T', 'T'), ('\\frac{M}{2\\pi}', 'M')), k('L4', '\\label{cc3}', '\\Lambda_0^4=', E),
  k('fr', "\\label{fir'}", ' = ', '\\equiv', ('g_{11}(r)', '\\Gr '), ('g_{22}(r)', '\\Gt '), ('D_2(r)', '\\Dd ')), k('ft', "\\label{fir'}", '&&= D_2(r)', '\\ge 0', ('?\\left.', ''), ('?\\right.', ''), ('?\\\\', '')), k('Dr', "\\label{fir'}", '\\Delta(r)=', E),
  k('L3c', 'to be given by \\ba\\nl &&\\Lambda_0^3 =', '\\Lambda_0^3 =', '\\h'), k('L4c', 'to be given by \\ba\\nl &&\\Lambda_0^3 =', '\\Lambda_0^4 =', ', \\\\'), k('D2', '\\label{d2r}', 'D_2(r) =', '\\le 0'), k('F2', "\\label{fit'}", '=', '\\equiv'),
  k('sr', 'The general solution of (\\ref{fir\'}) is given by', '\\s(r)=', E, ('\\int\\frac{r^2 d r}', '\\frac{r^2}'), ('F_1(r)', '\\Fa ')), k('o1', '\\label{orb}', '\\label{orb}', ' =', ('\\int\\frac{d r}', '\\frac{1}'), ('F_1(r)', '\\Fa ')), k('o2', '\\label{orb}', '= ', E, ('\\int\\frac{d\\theta}', '\\frac{1}'), ('F_2(\\theta)', '\\Fb ')),
  *[k('Y' + n, 'Written explicitly, they are', a, e, ('\\left(\\tau - \\frac{\\gamma^{01}}{\\gamma^{11}}\\s\\right)', '(-\\frac{\\gamma^{01}}{\\gamma^{11}})'), ('?\\frac{r^2(\\s)d\\s}', '\\frac{r^2}'), ('?\\frac{d\\s}', '\\frac{1}'), ('?\\hspace{4cm}', ''), ('?\\int', '')) for n, a, e in (('0', 't(\\tau,\\sigma) =', ',\\\\'), ('3', '\\phi_1(\\tau,\\sigma) =', ',\\\\'), ('4', '\\phi_2(\\tau,\\sigma) =', E))],
  *[k('s' + n, S4, p, e) for n, p, e in (('E', 'p_0\\equiv -E=', ',\\ea'), ('S1', 'p_2\\equiv S_1=', ',\\\\'), ('S2', 'p_3\\equiv S_2=', ', \\ea'), ('J1', 'p_5\\equiv J_1=', ',\\\\'), ('J2', 'p_6\\equiv J_2=', ',\\\\'), ('J3', 'p_7\\equiv J_3=', E))],
  k('F1', '\\label{firl}', '=', '\\equiv', ('D_4(\\rho)', '\\Dd ')), k('F4', '\\label{fial}', '&&=', '\\equiv', *[('C^{%s%s}' % (i, i), '\\C%s ' % v) for i, v in zip('567', 'efg')]),
  k('D4', 'to be given by \\ba\\nl D_4(\\rho)=', 'D_4(\\rho)=', '\\le 0', ('\\Lambda_1^\\mu\\mathcal{P}_\\mu', '\\LP '), *[('C^{%s%s}' % (i, i), '\\C%s ' % v) for i, v in zip('023', 'abc')]),
  k('u1', '\\s(\\rho)=R^2', '\\s(\\rho)=', ',\\h', ('\\int\\frac{d\\rho}', '\\frac{1}'), ('F_1(\\rho)', '\\Fa ')), k('u4', '\\s(\\rho)=R^2', '\\s(\\psi)=', E, ('\\int\\frac{d\\psi}', '\\frac{1}'), ('F_4(\\psi)', '\\Fb ')),
  *[k('J' + n, 'taken in conformal gauge \\ba\\nl &&J_{12}', 'J_{%s}=p_%s^{cg}=' % (n, i), e, ('?\\Lambda_0^7', '\\Lzg ')) for n, i, e in (('12', '5', ',\\\\'), ('34', '6', ',\\\\'), ('56', '7', E))],
  J('J13p', 'J_{24}^{\\pm}=', '\\\\ \\nl J_{14}', 1), J('J13m', 'J_{24}^{\\pm}=', '\\\\ \\nl J_{14}', -1), J('J14p', 'J_{23}^{\\pm}=', '\\\\ \\nl J_{15}', 1), J('J14m', 'J_{23}^{\\pm}=', '\\\\ \\nl J_{15}', -1), J('J15', 'J_{26}=', '\\\\ \\nl J_{16}', 1), J('J16', '-J_{25}=', '\\\\ \\nl J_{35}', 1),
  J('J35p', 'J_{46}^{\\pm}', '\\\\ \\nl J_{36}', 1), J('J35m', 'J_{46}^{\\pm}', '\\\\ \\nl J_{36}', -1), J('J36p', 'J_{45}^{\\pm}', E, 1), J('J36m', 'J_{45}^{\\pm}', E, -1)]}
