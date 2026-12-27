"""Strings on R x S^3 as a Neumann-Rosochatius system, with the subleading correction (1010.5465), and with a B-field on
AdS3 x S3 x T4 (1404.7644). (name, after, start, end[, replacements])"""
E = '\\eea'
R2 = [('\\log^22', '\\log^2 2')]
def pt(*r): return [('\\tilde{p}', '\\pt ')] + list(r)
S, A1, A2 = '\\label{CQSf}', 'The solutions for the parameters for the first case', 'The solutions for the parameters for the second case'
X3 = '\\label{3eqs}'
# 1611.00041
def pm(s): return [('?\\Lambda^{\\phi_{1%s}}' % s, '\\La '), ('?\\Lambda^{\\phi_{2%s}}' % s, '\\Lb '), ('?C_{\\phi_{1%s}}' % s, '\\Ca '), ('?C_{\\phi_{2%s}}' % s, '\\Cb '), ('?C_{\\theta_%s}' % s, '\\Ct ')]
TH = [('?\\theta_-', '\\theta '), ('?\\theta_+', '\\theta ')]
AP, CH = 'Here we explain how', '\\label{Es}'
# 1404.7644
DP = ('?\\Delta\\phi_1', '\\dph ')
LA = [('?\\Lambda^{\\phi_1}', '\\La '), ('?\\Lambda^{\\phi_2}', '\\Lb '), ('?\\Lambda^\\phi', '\\Lp '), ('?\\Lambda^{\\phi}', '\\Lp '), ('?\\Lambda^t', '\\Lt '), ('?\\Lambda^{t}', '\\Lt '), ('?{{\\phi_1}}', '{\\phi_1}')]
LI = [('\\Lambda^i', '\\Li ')]
def half(x, nl='\n'):                      # the incomplete integrals at the turning point x_m
    return [('?\\mathbf{%s}\\left(\\arcsin\\sqrt{\\frac{%s_p-%s}%s{%s_p-%s_m}},' % (a, x, x, n, x, x), '\\mathbf{%s}\\left(%s' % (b, m)) for a, b, m in (('F', 'K', ''), ('\\Pi', '\\Pi', '')) for n in ('', '\n')]
MN, YC, CC = '\\label{hes}', '\\label{ypm}', '\\label{chidef}'
RULES = {
'1010.5465': [
 ('c2', '&&\\chi\'^{2}=', '-\\chi^3+', '\\chi^2'), ('c1', '-\\chi^3+', '&&-\\left.', '\\chi-'), ('c0', '&&-\\left. \\frac{1-(1+v^2)W+[', '\\chi-', '\\right\\}'),
 ('s2', X3, '&&\\chi_p \\chi_m+\\chi_p \\chi_n+\\chi_m \\chi_n=', ',\\\\'), ('s3', X3, '\\chi_p \\chi_m \\chi_n=-', '.\\eea'),
 ('E', 'final form', '\\mathcal{E}\n=', ',\n\\\\'), ('J1', 'final form', '\\mathcal{J}_1=', ',\n\\\\'), ('J2', S, '\\mathcal{J}_2=', ',\n\\\\'),
 ('p', S, '&&p=', ', \\\\'), ('pt', S, '&&\\tilde{p}=', '.\\eea'),
 ('chi_p0', 'They are solved by', '&&\\chi_{p0}=', ', \\\\'), ('chi_p1', 'They are solved by', '&&\\chi_{p1}=', ',\n\\\\'), ('chi_p2', '\\label{chi}', '&&\\chi_{p2}=', ' \\\\\n'), ('chi_m1', '\\label{chi}', '&&\\chi_{m1}=', '.\\eea'),
 ('p0', '\\label{pex}', 'p=\\arcsin', ',\\eea'), ('J20', '\\label{j2ex}', '\\mathcal{J}_2=', ',\\eea'), ('v_0', '\\label{zms}', 'v_0=', ',\\h'), ('u_0', '\\label{zms}', 'u_0=', '.\\eea'),
 ('echr1', '\\label{echr1}', '\\mathcal{J}_1=', '.\\eea'), ('eps', '\\label{eps}', '\\epsilon=', '.\\eea'), ('IEJ1', '\\label{IEJ1}', '\\mathcal{J}_1 =', '.\\eea'),
 ('IEJ10', '\\label{IEJ10}', '\\mathcal{J}_1 =', '.\\eea'), ('pt1', '\\label{pt1}', '&&\\tilde{p}=', '.\\eea', [('\\varepsilon', '\\epsilon')]),
 ('kn1', '\\label{kn1f}', '\\sin^2(\\Phi/2)\n=', ' ,\\eea'), ('K12s', '\\label{K12s}', '\\sin\\Phi\n=\\tilde{\\Lambda}', ',\\eea'), ('fd', '\\label{fd}', '\\tilde{p}+', '=\\pm'), ('IEJ2', '\\label{IEJ2}', '\\mathcal{J}_1 =', ',\\eea'),
 # section 5
 ('v_1n', 'them can be solved independently', '&&v_1=', ',\n\\\\'), ('v_2n', 'them can be solved independently', '&&v_2=', ',\n\\\\'), ('W_1n', 'them can be solved independently', '&&W_1=', '.\\eea'),
 ('u_1n', 'Our next condition', 'u_1=', ',\\h'), ('u_2n', 'Our next condition', 'u_2=', ',\\eea'), ('K_1n', 'Our next condition', 'K_1=', ',\\eea'),
 ('SL1', '\\label{IEJ10SL}', '\\mathcal{J}_1 =\n', '\\\\ \n&&-\\left\\{', pt()), ('SL2', '\\label{IEJ10SL}', '\\right)\n\\\\ \n&&', ',\\eea', pt()),
 ('AFZr', '\\label{AFZr}', '\\label{AFZr}', '\n,\\eea'), ('OURr', '\\label{OURr}', '\\label{OURr}', '\n.\\eea'),
 # appendix
 ('ellKe', 'complete elliptic integrals\n\\cite{w}', '\\mathbf{K}(1-\\epsilon)=', '+\\ldots'), ('ellEe', 'complete elliptic integrals\n\\cite{w}', '\\mathbf{E}(1-\\epsilon)=', '+\\ldots'), ('Pie', 'complete elliptic integrals\n\\cite{w}', '\\Pi(-n|1-\\epsilon)=', '\n+\\ldots'),
 ('Piid', 'We use also the equality', '\\Pi(\\nu|m)=', ',\\eea'),
 ('chi_p1a', A1, '&&\\chi_{p1}=', ',\n\\\\'), ('chi_p2a', A1, '&&\\chi_{p2}=', ',\n\\\\'), ('chi_m1a', A1, '&&\\chi_{m1}=', ',\n\\\\'), ('chi_n1a', A1, '&&\\chi_{n1}=', ', \\eea'),
 ('v_1a', A1, '&&v_1=', ',\n\\\\'), ('v_2a', A1, '&&v_2=', ', \\eea'), ('u_1a', A1, '&&u_1=', ',\n\\\\'), ('u_2a', A1, '&&u_2=', ', \\eea'), ('W_1a', A1, '&&W_1=', ',\n\\\\'), ('K_1a', A1, '&&K_1=', '. \\eea'),
 ('Phia', A1, '\\Phi=\n', ' .\\eea', pt()),
 ('chi_p0b', A2, '\\chi_{p0}=', ', \\h'), ('chi_p1b', A2, '\\chi_{p1}=', ', \\h', pt()), ('chi_p2b', A2, '\\chi_{p2}=', ' , \\\\', pt()),
 ('chi_p20', A2, '&&\\chi_{p20}=', ',\n\\\\', pt(*R2)), ('chi_p21', A2, '&&\\chi_{p21}=', ',\n\\\\', pt(*R2)), ('chi_p22', A2, '&&\\chi_{p22}=', ', \\eea', pt()),
 ('chi_m1b', A2, '&&\\chi_{m1}=', ', \\\\', pt()), ('chi_m20', A2, '&&\\chi_{m20}=', ',\n\\\\', pt(*R2)), ('chi_m21', A2, '&&\\chi_{m21}=', ',\\eea', pt()),
 ('chi_n1b', A2, '&&\\chi_{n1}=', ',\n\\\\', pt()), ('chi_n20', A2, '&&\\chi_{n20}=', '\n\\\\  &&\\chi_{n21}', pt(*R2)), ('chi_n21', A2, '&&\\chi_{n21}=', ',\\eea', pt()),
 ('v_1b', A2, 'v_1=', ',\\h', pt()), ('v_2b', A2, 'v_2=', ',\n\\\\', pt()), ('v_20', A2, '&&v_{20}=', ', \\\\ \n&&v_{21}', pt()), ('v_21', A2, '&&v_{21}=', ',\n\\\\', pt(*R2)), ('v_22', A2, '&&v_{22}=', ',\n\\eea', pt()),
 ('u_1b', A2, '&&u_1=', ',\\h', pt()), ('u_2b', A2, 'u_2=', ', \\\\', pt()), ('u_20', A2, '&&u_{20}=', ', \\\\ \n&&u_{21}', pt(('\\log 2 (\\left(', '\\log 2 \\left('))), ('u_21', A2, '&&u_{21}=', ', \\\\ \n&&u_{22}', pt()), ('u_22', A2, '&&u_{22}=', ',\\eea', pt()),
 ('W_1b', A2, '&&W_1=', ', \\\\', pt()), ('W_20', A2, '&&W_{20}=', ',\n \\\\', pt(*R2)), ('W_21', A2, '&&W_{21}=', ',\\eea', pt()),
 ('K_1b', A2, '&&K_1=', ',\n\\\\', pt()), ('K_20', A2, '&&K_{20}=', ',\n\\\\  &&K_{21}', pt(*R2)), ('K_21', A2, '&&K_{21}=', '.\\eea', pt()),
],
'1404.7644': [
 ('dchi2', '\\label{cp2R}', '\\right)^2 &=&\n', '.\\eea'),
 ('s1', MN, '\\chi_p+\\chi_m+\\chi_n =', ',\n \\\\', [('-2+q^2)\\right)', '-2+q^2\\right)')]), ('s2', MN, '\\chi_m\\chi_n=', ',\n\\\\'), ('s3', MN, '\\chi_p\\chi_m\\chi_n=', ',\\eea'),
 ('phi1h', '\\label{1one}', '\\tau+', '\\eea', half('\\chi')), ('phi2h', '\\label{Isols}', '\\tau+', ',\\eea', half('\\chi')),
 ('E', '\\label{GMsEs}', 'E_s=', ',\\eea'), ('J1', '\\label{GMsEs}', 'J_1=', ',\\eea'), ('J2', '\\label{Jtf}', 'J_2=', ',\\eea'), ('dphi', '\\label{dtt}', '\\Delta\\phi_1 =', '.\\eea'),
 ('chi_p0', '\\label{4sol}', '\\chi_{p0}=', ',\n\\\\'), ('chi_p1', '\\label{4sol}', '\\chi_{p1}=', '\n\\\\  &&\\chi_{p2}'), ('chi_p2', '\\label{4sol}', '\\chi_{p2}=', '\n\\\\  &&W_1'), ('W_1', '\\label{4sol}', 'W_1=', '.\\eea'),
 ('J20', '\\label{J}', 'J_2=', ',\\eea'), ('dphi0', '\\label{Dtt}', '\\Delta\\phi_1=', ' ,\\eea'),
 ('u_1', '\\label{u1}', 'u_1=', ',\\eea', [('\\log 16)\\right]', '\\log 16\\right]')]), ('v_1', '\\label{v1}', 'v_1 =', ',\\eea'), ('u_2', '\\label{u2}', 'u_2 =', ',\\eea'), ('v_2', '\\label{v2}', 'v_2 =', '.\\eea'),
 ('EsJtp', '\\label{EsJtp}', 'E_s-J_1=', '.\\eea'), ('seps', '\\label{seps}', '\\epsilon=', '.\\eea'),
 ('u_0', '\\label{u0}', 'u_0=', ',\n\\\\', [DP]), ('v_0', '\\label{v0}', 'v_0=', '.\\eea', [DP, ('(J-', '(J_2-')]),
 ('EsJtpf', '\\label{EsJtpf}', 'E_s-J_1=', ',\\eea', [DP]), ('sepsf', '\\label{sepsf}', '\\epsilon=', '.\\eea', [DP]), ('Tdr', '\\label{Tdr}', 'E_s-J_1=', '.\\eea', [DP]),
 ('spin1', '\\label{1spin}', 'E_s-J_1=', ',\\eea'), ('spin1eps', '\\label{1spin}', '\\epsilon =', '.\\eea'),
 # appendix: AdS3
 ('ys1', '\\label{dxidy}', 'y_p+y_m+y_n=', ',\n\\\\', LA), ('ys2', YC, 'y_m y_n =', ',\n\\\\', LA), ('ys3', YC, 'y_p y_m y_n=', '.\\eea', LA),
 ('t', '\\label{tsol}', 'tau+', '\n\\\\ \\label{Ff}', half('y') + LA), ('phi', '\\label{Ff}', '\\tau +', ',\\eea', half('y') + LA),
 ('Es', '\\label{Ess}', 'E_s=', ',\n\\\\', LA), ('S', '\\label{Ss}', 'S=', ',\\eea', LA),
 # S3
 ('xs1', CC, '\\chi_p+\\chi_m+\\chi_n =', ',\\eea', LA), ('xs2', CC, '\\chi_m\\chi_n=\n', ',\\eea', LA), ('xs3', CC, '\\chi_p\\chi_m\\chi_n=', '.\\eea', LA),
 ('phi1', '\\label{thetatsol}', '\\tau+', '.\\eea', half('\\chi') + LA), ('phi2', '\\label{thetasol}', '\\tau+', ',\\eea', half('\\chi') + LA),
 ('phi2c', '\\label{thetasol}', '\\tau+', ',\\eea', half('\\chi') + LA + [('\\frac{C_{\\phi_1}}', '\\frac{C_{\\phi_2}}')]),
 ('Ci', '\\label{Ci}', 'C_i=', '.\\eea', LI), ('JiT', '\\label{T4solJi}', 'J_i^T =', '.\\eea', LI), ('Vc2', '\\label{Vc}', '\\\\  &&', '=0.\\eea', LA + LI),
 ('J1g', '\\label{Jtsol}', 'J_1 =', '.\\eea', LA), ('J2g', '\\label{Jsol}', 'J_2=', ',\\eea', LA),
],
'1611.00041': [
 ('bp', '\\\\  &&+\\frac{q \\sin^2 \\theta_+}', '\\\\  &&+', '\\\nd\\phi_{1+}', TH), ('bm', '\\label{Bour}', '\\\\  &&+\\frac{q \\sin^2 \\theta_-}', '\\\nd\\phi_{1-}', TH),
 ('U1', '\\label{U1}', 'U_1(r)&=&', ',\\eea', [('\\Bigg\\{', '\\{'), ('\\Bigg\\}', '\\}')] + LA),
 ('U2', '\\label{U2}', 'U_2(\\theta_{+})&=&', ',\\eea', [('\\Bigg\\{', '\\{'), ('\\Bigg\\}', '\\}')] + pm('+') + TH), ('U3', '\\label{U3}', 'U_3(\\theta_{-})&=&', ' ,\\eea', [('\\Bigg\\{', '\\{'), ('\\Bigg\\}', '\\}')] + pm('-') + TH), ('U4', '\\label{U4}', 'U_4=', '=const', [('\\Lambda^w', '\\Lw ')]),
 ('ys1', '\\label{dxi}', 'y_p+y_m+y_n=', ',\n\\\\', LA), ('ys2', YC, 'y_m y_n =', ',\n\\\\', LA), ('ys3', YC, 'y_p y_m y_n=', '.\\eea', LA),
 ('t', '\\label{tsol}', 'tau+', ',\n\\\\ \\label{Ff}', half('y') + LA), ('phi', '\\label{Ff}', '\\tau +', ',\\eea', half('y') + LA),
 ('Ed', '\\label{Es}', '\\int\n', ' d\\xi', LA), ('Sd', '\\label{S}', '\\int\n', 'd\\xi', LA), ('Es', '\\label{Ess}', 'E_s=', ',\n\\\\', LA), ('S', '\\label{Ss}', 'S=', ',\\eea', LA),
 ('f1', '\\label{Xt1m}', '\\frac{d\\tilde{X}^{\\phi_{1-}}}{d\\xi}=', ',\\eea', pm('-') + TH), ('f2', '\\label{Xt2m}', '\\frac{d\\tilde{X}^{\\phi_{2-}}}{d\\xi}=', '.\\eea', pm('-') + TH),
 ('J1d', '\\label{J1m}', '\\int', '\nd\\xi', pm('-') + TH), ('J2d', '\\label{J2m}', '\\int', '\nd\\xi', pm('-') + TH), ('J1pd', '\\label{J1p}', '\\int', '\nd\\xi', pm('+') + TH), ('J2pd', '\\label{J2p}', '\\int', '\nd\\xi', pm('+') + TH),
 ('a_0', AP, 'a_0=', ', \\eea', pm('-')),
 ('a_1', AP, 'a_1&=&', ',\\eea', pm('-')),
 ('a_2', AP, 'a_2&=&', ',\\eea', pm('-')),
 ('a_3', AP, 'a_3&=&', ',\\eea', pm('-')),
 ('a_4', AP, 'a_4&=&', ',\\eea', pm('-')),
 ('a_5', AP, 'a_5&=&', ',\\eea', pm('-')),
 ('a_6', AP, 'a_6&=&', ',\\eea', pm('-') + [('129(\\left(', '129\\left(')]),
 ('a_7', AP, 'a_7&=&', ' ,\\eea', pm('-')),
 ('a_8', AP, 'a_8&=&', ',\\eea', pm('-')),
 ('a_9', AP, 'a_9&=&', ',\\eea', pm('-')),
 ('a_10', AP, 'a_{10}&=&', '.\\eea', pm('-')),
 ('a_4c', AP, 'a_4&=&', ',\\eea', [('\\left(12\\Lambda^{\\phi_{1-}}\\right)^{2}', '12\\left(\\Lambda^{\\phi_{1-}}\\right)^{2}')] + pm('-')), ('a_7c', AP, 'a_7&=&', ' ,\\eea', [('97\\alpha^{2}\\left(97', '\\alpha^{2}\\left(97')] + pm('-')),
 ('a_6c', AP, 'a_6&=&', ',\\eea', [('129(\\left(', '129\\left('), ('-\\sin\\varphi\\left(5C', '\\right)-\\sin\\varphi\\left(5C'), ('-8\\sin\\varphi\\right)\\right)', '-8\\sin\\varphi\\right)')] + pm('-')),
],
}
