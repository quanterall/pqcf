"""Rules for arXiv:0711.1524, 0706.1443: membranes on AdS4 x S7 and strings on AdS5 x S5 that reduce to spin chains. A derivative is one variable:
d + coordinate + direction, with r, w (the phase of W_a, W_i without the part linear in tau, also the paper's mu_a, f_i, g_a), al, ta, vp, ph, pt, ps, th, ro =
r, w, alpha, alpha-tilde, varphi, phi, phi-tilde, psi, theta, rho and z, x, e, t = tau, sigma_1 or xi, sigma_2 or eta, t = kappa tau. mk, nk = mu_k, nu_k."""
E = '.\\ea'; C = ',\\ea'
DIR = [('0', 'z'), ('1', 'x'), ('2', 'e'), ('t', 't'), ('\\s', 'x'), ('\\xi', 'x'), ('\\eta', 'e'), ('m', 'm'), ('n', 'n'), ('i', 'i')]
VAR = [('r_', 'r_'), ('\\varphi_', 'w_'), ('\\mu_', 'w_'), ('f_', 'w_'), ('g_', 'w_'), ('\\rho_', 'ro_'), ('\\tilde{\\alpha}', 'ta'), ('\\alpha', 'al'), ('\\varphi', 'vp'), ('\\tilde{\\phi}', 'pt'), ('\\phi', 'ph'), ('\\psi', 'ps'), ('\\theta', 'th')]
D = [('~\\p_%s%s' % (d, v), '\\d%s%s_' % (w[:-1], e) if w[-1] == '_' else '\\d%s%s ' % (w, e)) for v, w in VAR for d, e in DIR]
G = [('~\\nl', ''), ('?\\omega_ir_i', '\\omega_i r_i'), ('~\\mathcal{R}', 'R'), ('~\\lambda^0', '\\lz '), ('~\\tilde{A}', 'A'), ("~r_a'^2", '\\drx_a^2'), ("~\\mu'_a", '\\dwx_a'), ('~\\int dt d\\s', ''), ('~\\int d\\tau d\\s', '')] + D + [('#sums', '')]
K = [('~\\mu_1', '\\mk_1'), ('~\\nu_1', '\\nk_1')]
KN = [('?\\mu_k', '\\mk_k'), ('?\\mu_n', '\\mk_n'), ('?\\nu_k', '\\nk_k'), ('?\\nu_n', '\\nk_n')]
def mn(a, b): return [('?\\delta_{m}^{0}', '(1)' if a == '0' else '(0)'), ('?\\delta_{n}^{0}', '(1)' if b == '0' else '(0)'), ('\\p_m', '\\p_' + a), ('\\p_n', '\\p_' + b)]
def r(name, after, start, end, *more): return (name, after, start, end, list(more) + G)
RULES = {
'0711.1524': [
 r('L', 'the membrane Lagrangian takes the form', '&&\\mathcal{L}=', '+\\Lambda_S'), r('Lr', 'and receive (prime is used', '&&\\mathcal{L}=', ' +\n\\Lambda_S'), r('A2', 'and receive (prime is used', 'A^2\\equiv', '$. A single'),
 r('mu', 'Lagrangian gives \\ba\\nl', '=', C), r('Ln', 'effective Lagrangian for the coordinates', '&&L=', '\\\\ \\nl\n&&+\\Lambda'),
 r('H', 'the first two constraints give', '&&', '=\\frac{A^2+'), r('Hr', 'the first two constraints give', 'r_a^2\\right]=', ',\n\\\\'), r('G1', '\\label{effcs}', '&&', '=0'),
 r('E', 'given by \\ba\\nl\nE=', 'E=', '\\int'), r('J', 'given by \\ba\\nl\nE=', 'J_a=', ',\\h a=1,2', ('\\int\nd\\xi', '')), r('EJ', 'energy-charge relation \\ba\\nl', '\\nl\n', '\\frac{E}{\\kappa}'), r('sEJ', 'in conformal gauge is', '\\nl\n', '\\frac{E}{\\kappa}', ('\\sum_{a}', '\\sum_{a=1}^{3}')),
 r('Lk', 'we obtain the following expression for the membrane', '&=&', '+\n\\Lambda_S', *KN), r('Lc', 'restrictions lead to', '&=&', '\n+\\Lambda_S'), r('Ls', 'we will receive', '}{1-\\epsilon^2}=', E), r('lt', 'conjugated to', '\\tilde{\\lambda}=', E)],
'0706.1443': [
 *[r('sG' + a + b, 'For this ansatz, $G_{mn}$ reduces to', 'G_{mn}=\n', E, *mn(a, b)) for a, b in ('00', '01', '11')],
 r('s00', 'finite. The result is', '&&G_{00}=', ',\n\\\\'), r('s11', 'finite. The result is', '&&G_{11}=', ',\n\\\\'), r('s01', 'finite. The result is', '&&G_{01}=', E),
 r('sS1', 'action after introducing the variable', '\\mathcal{L}_{SC}=\n', '+\n\\frac{1}{\\kappa}'), r('sS2', '\\label{nstra}', '&=&', '\n\\\\ \\nl &+&\\frac{1}{\\kappa}'), r('sJ', 'total angular momentum of the string', '=', '\\equiv J'),
 r('c1', 'coefficients in the action become', '=', ',\\h'), r('c2', 'coefficients in the action become', '{\\kappa}=', C), r('sS3', '(\\ref{nstra}) reduces to', 'S&=&', E), r('sS4', '\\label{rsa}', 'S&=&', '\\\\\n\\nl &+&'), r('sS5', '\\label{saeps}', '&=&', C),
 *[r('mG' + a + b, '\\label{mimpc}', 'G_{mn}=', C, *mn(a, b)) for a, b in ('00', '02', '12')],
 *[r('mN' + a + b, '(\\ref{mimpc}) takes the form', 'G_{mn}=', E, ('\\p_n\\alpha\\p_m\\tilde{\\phi}', '\\p_n\\alpha\\p_m\\tilde{\\phi})'), *mn(a, b)) for a, b in ('00', '01', '12')],
 r('m00', 'simplify to \\ba\\nl &&G_{00}', '&&G_{00}=', ',\n\\\\'), r('m0i', 'simplify to \\ba\\nl &&G_{00}', '&&G_{0i}=', C), r('dai', 'membrane Lagrangian, we replace', '=\n', '\\ea'),
 r('Lk', '\\label{limml}', '&=&', '\n+\\Lambda_S', *KN), r('Lc1', '\\label{rml}', '&=&', '\n+\\Lambda_S', *K), r('Lc2', '\\left[\\sum_{a=1}^{2}r_a^2-(1-a^2)\\right]\\\\ \\nl', '&=&', '\n\\\\ \\nl &+&'),
 r('Ls', '\\label{rfc}', '&=&', C), r('lt', 'is the angular momentum conjugated to', '\\tilde{\\lambda}=', E),
 r('n00', 'Correspondingly, the induced\nmetric takes the form', '&&G_{00}=', ',\\\\'), r('n11', 'Correspondingly, the induced\nmetric takes the form', '&&G_{11}=', ',\\\\'), r('n01', 'Correspondingly, the induced\nmetric takes the form', '&&G_{01}=', E),
 r('nL', 'the string Lagrangian\nis given by', '&=&', ' +\n\\Lambda_S'), r('nA', 'where \\ba\\nl\nA^2\\equiv', '\\equiv', E), r('nLc', 'solution into (\\ref{NRsl}), one arrives at', '&=&', ' +\n\\Lambda_S'), r('nLn', 'constant term $\\sim\\kappa^2$', '=', ' +\n\\Lambda_S'),
 r('nLk', '(\\ref{NRsl}) and in the constraint $G_{01}=0$', '&=&', '\n+ \\Lambda_S'), r('nGk', '(\\ref{NRsl}) and in the constraint $G_{01}=0$', '\\ea \\ba\\nl\n&&', '=0'), r('nLl', '\\label{NRlim}', '&=&', ' +\n\\Lambda_S'),
 r('ML', 'The above ansatz reduces', '&=&', ' +\n\\Lambda_S'), r('MA', '\\label{NRml}', '\\equiv', E), r('MLn', 'Neumann-Rosochatius type Lagrangian \\ba', '&=&', ' \\\\\n\\nl &+&\\Lambda_S'),
 r('MLk', '(g_1,g_2)=(\\tilde{\\alpha}', '&=&', ' +\n\\Lambda_S'), r('MGk', '(g_1,g_2)=(\\tilde{\\alpha}', '\\ea \\ba\\nl\n&&', '=0'), r('MLl', '\\label{MNRlim}', '&=&', '\n\\\\ \\nl &+&'), r('MLp', '\\label{MNRlimp}', '&=&', E, ('\\left[(\\p_\\xi\\tilde', '\\left[\\p_\\xi\\tilde'))]}
