"""Rules for 0806.1085, 0807.3134, 0810.2171, 0807.0566: magnons and single spikes of the same system. In the names: alpha for the membranes'
A-tilde, zpp, zmm = z_+^2, z_-^2, zp = z_+, sn = sn^2(C xi|m). Of the phases, which contain incomplete elliptic integrals, the derivative
with respect to C xi is taken: F and C xi become 1, Pi(am(C xi), n|m) becomes 1/(1 - n sn)."""
E = '\\eea'
PH = '\\frac{1}{1+\\frac{\\zpp -\\zmm }{1-\\zpp }\\sn }'
R = [('~\\bigg \\vert', '|'), ('~\\bigg\\vert', '|'), ('~\\tilde{A}', '\\alpha '), ('~\\tilde{\\kappa}', '\\kappa '), ('~\\tilde{M}', 'M'), ('~/\\alpha^2\\omega_1^2', '/(\\alpha^2\\omega_1^2)'), ('~/\\alpha^2\\omega_1}', '/(\\alpha^2\\omega_1)}'), ('~/\\alpha \\omega_1}', '/(\\alpha\\omega_1)}'), ('~\\hat{C}_2', '\\Cz '), ('~\\check{C}_2', '\\Cz '),
     ('~\\mathcal{J}_1(k)', '\\mathcal{J}_1'), ('~\\mathcal{J}_2(k)', '\\mathcal{J}_2'), ('~\\mathcal{J}^2_2(k)', '\\mathcal{J}_2^2'), ('~\\mathcal{J}^2_2', '\\mathcal{J}_2^2'),
     ('~F\\left(am(C\\xi)|m\\right)', '1'), ('~\\Pi\\left(am(C\\xi),-\\frac{z^2_+-z^2_-}{1-z^2_+}|m\\right)', PH), ('~C\\xi-', '1-'), ('~z^2_-', '\\zmm '), ('~z^2_+', '\\zpp '), ('~z_+', '\\zp '),
     ('~\\tilde{\\theta}_0', '\\tz '), ('~\\tilde{\\theta}_1', '\\to '), ('~&-&', '-'), ('~p_1', 'p'), ('~\\Delta\\varphi_1', '\\Dphi '), ('~\\Delta\\varphi', '\\Dphi ')]
def r(name, after, start, end, *more): return (name, after, start, end, list(more) + R)
ZPM = lambda after: [r('zp2', after, 'z^2_\\pm=', ', \\\\', ('\\pm\\sqrt', '+\\sqrt')), r('zm2', after, 'z^2_\\pm=', ', \\\\', ('\\pm\\sqrt', '-\\sqrt'))]
Y = lambda after, y: [r('y1', after, '&&%s_1=' % y, ',\\h'), r('y2', after, '%s_2=' % y, E)]
SSD = [r('sN', '\\label{DiffJ12}', '&\\equiv&', '.\\eea'),
       r('sdiff', '\\label{DiffJ12}', '&=&', ',\\\\\n', ('~\\arcsin N(\\mathcal{J}_1,\\mathcal{J}_2)', '\\arcsin(\\Nf)'), ('~N(\\mathcal{J}_1,\\mathcal{J}_2)', '\\Nf '))]
TW = ('~\\frac{2\\beta', '\\frac{\\beta')                                           # the phases without the factor 2
F12 = lambda s1, e1, s2, e2: [r('f1', 'now read \\bea', s1, e1), r('f1c', 'now read \\bea', s1, e1, TW), r('f2', 'now read \\bea', s2, e2), r('f2c', 'now read \\bea', s2, e2, TW)]
def KX(pre, after, eps='\\epsilon'):
    L = ['K_e', 'K_{11}', 'K_{12}', 'K_{2}', 'K_{\\varphi 1}', 'K_{\\varphi 2}', 'K_{\\varphi 3}']; N = ['K_e', 'K_11', 'K_12', 'K_2', 'K_f1', 'K_f2', 'K_f3']
    return [r(pre + n, after, l + ' \\propto' if l == 'K_e' else l + '\\propto', '.\\eea' if n == 'K_f3' else '\\\\') for n, l in zip(N, L)]
ELL = [r('ellK', '\\section{$\\epsilon$-Expansions}', '\\propto', ',\n\\\\', ('~O(\\epsilon)', '0')), r('ellE', '\\section{$\\epsilon$-Expansions}', '\\mathbf{E}(1-\\epsilon)\\propto', '\\\\', ('~O(\\epsilon)', '0')), r('ellPi', '\\Pi(n|1-\\epsilon)\\propto', '\\propto', '.\\eea', ('~O(\\epsilon)', '0'))]
KS = 'The expansions for the coefficients in'
RULES = {
'0806.1085': [
 # Section 3 and appendix A: the map to the complex sine-Gordon system
 r('detG', '\\label{equiv1}', '=', '.\\eea', ('R^2', '')),
 r('Cphi', 'In the general case, the relation', 'C_\\phi=', ',\\eea'), r('Aq', 'In the general case, the relation', '\\frac{A^2}{\\beta^2}=', ',\\eea', ('\\biggl\\{', '\\{'), ('\\biggr\\}', '\\}')),
 r('Cxq', 'In the general case, the relation', 'C_\\chi^2=', '\n,\\eea'),
 r('GCphi', '\\label{GMp}', 'C_\\phi=', ',\\h'), r('GA2', '\\label{GMp}', 'A^2=', ', \\h'), r('SCphi', 'This results in', 'C_\\phi=', ', \\\\'), r('SA2', '\\label{SSp}', 'A^2=', ', \\\\'), r('SCx', '\\label{SSp}', 'C_{\\chi}=', ',\\h'),
 r('Sphi2', '\\label{phis}', '\\sin^2(\\phi/2)=', ',\\eea', ('~\\left(C\\xi\\right)', '(\\Cx )')), r('SCc', '\\label{phis}', 'C=', '.\\eea'), r('Schi', 'into (\\ref{kfi}) one can find', '\\chi=\\tilde{\\chi}=', '.\\eea', ('~\\left(C\\xi\\right)', '(\\Cx )')),
 r('X3', '\\label{fisS3}', '=', '.\\eea', ('~cn^2(C\\xi|m)', '\\cn '), ('~sn^2(C\\xi|m)', '\\sn ')), r('D3', 'C_2=0$, and', 'D=', ',\\h'), r('n3', 'C_2=0$, and', 'n=', '.\\eea'),
 # 4.1.1, 4.1.2: one angular momentum
 r('tps2', '\\label{tps2}', '=', '.\\eea', ('\\pm\\alpha', '\\alpha')),
 r('g_cmin', '\\label{FSgms}', '\\cos\\theta_{min}\\equiv', ',\\\\'), r('g_C', '\\label{FSgms}', 'C=\\mp', ',\n\\h'), r('g_m', '\\label{FSgms}', '\\h\nm\\equiv', ',\n\\eea'), r('g_cmax', '\\label{AFZ}', '\\cos\\theta_{max}\\equiv', '\n.\\eea'),
 r('g_f1', 'one can find \\cite{PBMv3}', 'f_1=', ',\\eea', ('~\\left[\\xi+', '\\left[1+'), ('~\\Pi\\left(am(C\\xi-\\mathbf{K}),-\\frac{m}{\\kappa^2}\\bigg\\vert m\\right)', '\\frac{\\Cc }{1+\\frac{m}{\\kappa^2}\\snk }')),
 r('g_f1c', 'one can find \\cite{PBMv3}', 'f_1=', ',\\eea', ('~\\left[\\xi+', '\\left[1-'), ('~\\frac{\\sqrt{\\alpha^2-\\beta^2}}{\\omega_1^2}', ''), ('~\\Pi\\left(am(C\\xi-\\mathbf{K}),-\\frac{m}{\\kappa^2}\\bigg\\vert m\\right)', '\\frac{1}{1-\\frac{m\\omega_1^2}{\\kappa^2}\\snk }')),
 r('g_X', '\\label{sin1}', '=', '.\\eea', ('~sn^2\\left(C\\xi-\\mathbf{K}|m\\right)', '\\snk '), ('~dn^2\\left(C\\xi-\\mathbf{K}|m\\right)', '\\dnk ')),
 r('g_E', 'In accordance with (\\ref{cqs}), we have', '{\\theta\'}\n=', ',\\\\'),
 r('g_J', '\\mathcal{J}&\\equiv&', '\\right)\n=', ',\\eea'), r('g_EJ', 'which leads to\n\\bea \\mathcal{E}_s - \\mathcal{J}=', '=', '. \\eea'), r('g_EJc', 'which leads to\n\\bea \\mathcal{E}_s - \\mathcal{J}=', '=', '. \\eea', ('~\\alpha^2\\omega_1}\\left[', '\\alpha^2\\omega_1^2}\\left[')), r('g_p', 'worldsheet momentum can be expressed as', "f'_1=", '.\\eea'),
 r('g_Ev', 'can be simplified as follows', '\\mathcal{E}_s=', ',\\h'), r('g_Jv', 'can be simplified as follows', '\\mathcal{J}=', ',\\\\'), r('g_EJv', 'can be simplified as follows', '\\mathcal{E}_s-\\mathcal{J}=', ',\n\\\\'), r('g_pv', 'can be simplified as follows', '&&p=', '.\\eea'),
 r('g_v0', 'For $p$ to be finite', 'v_0(p)=', ',\\h'), r('g_v1', 'For $p$ to be finite', 'v_1(p)=', ',\\\\'), r('g_v2', 'For $p$ to be finite', 'v_2(p)=', '.\\eea'), r('g_eps', 'and $p$ \\bea \\epsilon', '=', '.\\eea', ('~\\exp{\\left(', '\\exp\\left('), ('~\\right)}', '\\right)')),
 r('g_disp', 'we derive \\bea', '\\mathcal{J}=', ',\\eea', ('~\\exp{\\left(', '\\exp\\left('), ('~\\right)}', '\\right)')),
 r('s_cmax', '\\label{FSsss}', '\\cos\\theta_{max}\\equiv', ',\\\\'), r('s_C', '\\label{FSsss}', 'C=\\pm', ',\n\\h'), r('s_m', '\\label{FSsss}', 'm\\equiv', '. \\eea'),
 r('s_f1', 'the new modulus $m$ is positive again', 'f_1=\\pm', '.\\eea', ('~\\Pi\\left(am(C\\xi),\\beta^2/\\alpha^2-1|m \\right)', '\\frac{1}{1-(\\beta^2/\\alpha^2-1)\\sn }'), ('~\\left(\\frac{\\alpha}{\\beta}\\sigma+\\tau\\right)', '\\frac{1}{\\beta \\Cc }')),
 r('s_f1c', 'the new modulus $m$ is positive again', 'f_1=\\pm', '.\\eea', ('~\\Pi\\left(am(C\\xi),\\beta^2/\\alpha^2-1|m \\right)', '\\frac{1}{1+(\\beta^2/\\alpha^2-1)\\sn }'), ('~\\left(\\frac{\\alpha}{\\beta}\\sigma+\\tau\\right)', '\\frac{1}{\\beta \\Cc }')),
 r('s_E', 'string solution. By using (\\ref{cqs}), we receive', "{\\theta'}\n=", ',\\\\'), r('s_J', 'string solution. By using (\\ref{cqs}), we receive', "f'_1+\\omega_1\\right)\n=", '.\n\\eea'), r('s_dphi', 'In addition, we compute', "f'_1=", '.\\eea'),
 r('s_Ev', 'we can rewrite these as', '\\mathcal{E}_s=', ',\\h'), r('s_Jv', 'we can rewrite these as', '\\mathcal{J}=', ',\\\\'), r('s_dv', 'we can rewrite these as', '\\Delta\\varphi=', '\\\\ \n'), r('s_Edv', 'we can rewrite these as', '\\mathcal{E}_s-\\Delta\\varphi=', '.\\eea'),
 r('s_J0', 'impose $\\mathcal{J}$ to remain finite', '\\mathcal{J}=', ',\\h'), r('s_v1', 'impose $\\mathcal{J}$ to remain finite', 'v_1=', ',\\h'), r('s_v2', 'impose $\\mathcal{J}$ to remain finite', 'v_2=', '.\\eea'),
 r('s_eps', '$\\Delta\\varphi$ and $\\mathcal{J}$', '\\epsilon=', '.\\eea'), r('s_Ed', 'and the finite result is', '\\frac{\\sqrt{\\lambda}}{\\pi}\n', '\\\\\n'), r('s_Ed2', '\\label{ssS2c}', '\\frac{\\sqrt{\\lambda}}{\\pi}\n', ',\\eea'),
 # 4.2: two angular momenta
 *ZPM('\\label{tS3eq}'), *Y('\\label{tS3eq}', 'y'), r('C3', '\\label{tS3sol}', 'C=\\mp', ',\\h'), *F12('f_1=', ',\\\\', 'f_2=', '.\\eea'),
 r('HS', 'has been found to be', '&=&', ',\\eea', ('~\\cosh(\\tilde{\\theta}/2)', '\\ch '), ('~\\cosh^2(\\tilde{\\theta}/2)', '\\ch^2'), ('~\\sinh^2(\\tilde{\\theta}/2)', '(\\ch^2-1)'), ('~&-&', '-')), r('HSch', '\\bea \\cosh(\\tilde{\\theta}/2)', '=', '.\\eea'),
 r('E', 'now\ngives\n\\bea', '&&\\mathcal{E}_s\n=', ', \\\\'), r('J1', 'now\ngives\n\\bea', '\\mathcal{J}_1=', ', \\\\'), r('J2', 'now\ngives\n\\bea', '\\mathcal{J}_2=', ', \\\\'), r('dphi', 'now\ngives\n\\bea', '&&\\Delta\\varphi=', '.\\eea'),
 r('v_0', '\\label{j1j2}', 'v_0=', ',\\h'), r('u_0', '\\label{j1j2}', 'u_0=', ','), r('v_1', '\\label{j1j2}', 'v_1=', ',\n\\\\'), r('v_2', '\\label{j1j2}', 'v_2=', ',\\\\'), r('u_1', '\\label{j1j2}', 'u_1=', ',\\h'), r('u_2', '\\label{j1j2}', 'u_2=', '. \\eea'),
 r('eps', '\\label{es}', '\\epsilon=', '.\\eea'), *SSD, r('disp', '\\label{ssS3c}', '\\frac{\\sqrt{\\lambda}}{\\pi}\n', '.\\eea'),
 *KX('', KS), *ELL,
 # appendix A: infinite size
 r('i_f1', '\\label{gmsol}', 'f_1=\\arctan\\left[', '\\tanh'), r('i_f1s', 'for $\\theta$ and $f_1$ are', '\\arctan\\left[', '\n\\tanh'),
 r('i_Cs', 'where we used a short notation', '\\equiv', '.\n\\eea', ('~\\frac{\\sigma\\alpha/\\beta+\\tau}', '\\frac{1/\\beta}')),
 r('i_t0', 'The solutions of Eqs.(\\ref{tsol}), (\\ref{f1s}) and\n(\\ref{f2s}) are given by', '\\sin^2\\theta_0\\equiv', ',\\h'), r('i_C3', 'The solutions of Eqs.(\\ref{tsol}), (\\ref{f1s}) and\n(\\ref{f2s}) are given by', 'C\\equiv', '.\\eea', ('\\theta_0', '\\tz ')),
 r('i_phi1', 'coordinates $\\varphi_j=\\omega_j\\tau+f_j$', '\\arctan\\left\\{', '\n\\tanh'),
],
}
RULES['0807.3134'] = [
 r('thp2', "From the NR Hamiltonian", "\\theta'^2(\\xi)=", '. \\eea'), r('C_1', 'Eqs.(\\ref{Cac}) and (\\ref{01R}) give', 'C_1=-C_3=', '.\n\\eea'),
 *ZPM('\\label{tS3eq}'), *Y('\\label{tS3eq}', 'y'), r('C3', '\\label{tS3sol}', 'C=\\mp', ',\\h'), r('f1', 'Using the solution for $\\theta(\\xi)$ in', 'f_1=-f_3=', ',\\\\'), r('f1c', 'Using the solution for $\\theta(\\xi)$ in', 'f_1=-f_3=', ',\\\\', ('~\\frac{2(\\kappa/2)^2', '\\frac{(\\kappa/2)^2')), r('f2', 'Using the solution for $\\theta(\\xi)$ in', 'f_2=-f_4=', '\\xi.\\eea'),
 r('zg', 'where the constant $z_{+}', 'z^2_{+}=', '\\qquad'), r('zs', '{\\rm and}\\qquad z^2_{+}', '=', '\n\\qquad'),
 r('gE', '\\subsubsection{Giant magnon}', '&&\\mathcal{E} =', ', \\\\'), r('gJ1', '\\subsubsection{Giant magnon}', '\\mathcal{J}_1=', ', \\\\'), r('gJ2', '\\subsubsection{Giant magnon}', '\\mathcal{J}_2=', ',\\h'), r('gp', '\\label{pws}', '\\\\  &-&', '.\\eea', ('\\frac{2\\beta', '-\\frac{2\\beta')),
 r('gdisp', '\\label{IEJ1}', '\\mathcal{J}_1 =', '.\\eea'),
 r('E', '\\subsubsection{Single spike}', '&&\\mathcal{E}\n=', ', \\\\'), r('J1', '\\subsubsection{Single spike}', '\\mathcal{J}_1=', ', \\\\'), r('J2', '\\subsubsection{Single spike}', '\\mathcal{J}_2=', ', \\\\'), r('dphi', '\\subsubsection{Single spike}', '&&\\Delta\\varphi_1=', '.\\eea'),
 r('sJ', 'From these, we obtain', '\\mathcal{J}_1=', ',\\eea'), r('disp', '\\label{ssS3c}', '\\Delta\\varphi_1=', '.\\eea'),
]
M2 = lambda gm, ss: [
 *ZPM('\\label{tS3eq}'), *Y('\\label{tS3eq}', 'q'), r('C3', '\\label{tS3sol}', 'C=\\mp', ',\\h'), *F12('\\mu_1=', ',\\\\', '\\mu_2=', ',\\eea'),
 r('gE', gm, '&&\\mathcal{E}', ', \\\\', ('~=\\frac{2', '\\frac{2')), r('gJ1', gm, '\\mathcal{J}_1=', ', \\\\'), r('gJ2', gm, '\\mathcal{J}_2=', '.\\eea'), r('gp', '\\label{pws}', '\\\\  &-&', '.\\eea', ('\\frac{2\\beta', '-\\frac{2\\beta')),
 r('gdisp', '\\label{IEJ1}', '\\mathcal{J}_1 =', '.\\eea'),
 r('E', ss, '&&\\mathcal{E}\n=', ', \\\\'), r('J1', ss, '\\mathcal{J}_1=', ', \\\\'), r('J2', ss, '\\mathcal{J}_2=', ', \\\\'), r('dphi', ss, '&&\\Delta\\varphi_1=', '.\\eea'), *SSD, r('disp', '\\label{ssS3c}', '\\Delta\\varphi_1=', '.\\eea'),
 r('i_t0', "$\\tilde{\\kappa}^2=\\omega_1^2$ in (\\ref{mtsol})", '\\sin^2\\tilde{\\theta}_0=', ',\\h'), r('i_D0', "$\\tilde{\\kappa}^2=\\omega_1^2$ in (\\ref{mtsol})", 'D_0=', ',\n\\\\'), r('i_t1', 'For the SS-like solutions when', '\\sin^2\\tilde{\\theta}_1=', ',\\h'), r('i_D1', 'For the SS-like solutions when', 'D_1=', ',\n\\\\')]
RULES['0810.2171'] = M2('\\subsubsection{The M2-brane GM}', '\\subsubsection{The M2-brane SS}') + [
 r('kdisp', 'leading finite-size correction as', '&&\\mathcal{E}-\\mathcal{J}_1(k) =', '.\\eea'), r('sdisp', 'Analogously, for the SS case', '\\Delta\\varphi_1=', '\\\\ \n')]
RULES['0807.0566'] = M2('\\subsection{The GM analogue}', '\\subsection{The SS analogue}') + [
 r('Cphi', '\\equiv (Q\\mathcal{R})^2\\tilde{M}^2', 'C_\\phi=', ', \\eea'), r('Aq', '\\label{prels}', '\\frac{A^2}{\\beta^2}=', ',\\eea'), r('Cxq', '\\label{prels}', 'C_\\chi^2=', ',\\eea'), r('Y', '\\label{prels}', 'Y=', ',\\h'), r('Omega', '\\label{prels}', '\\Omega=', ',\\h'),
 r('GCphi', '\\subsection{Examples: GM', 'C_\\phi=', ',\\h'), r('GA2', '\\label{MGMf}', 'A^2=', ', \\h'), r('SCphi', '\\label{MGMf}', 'C_\\phi=', ', \\\\'), r('SA2', '\\label{MSSf}', 'A^2=', ',\n\\\\'), r('SCx', '\\label{MSSf}', 'C_{\\chi}=', ',\\h'),
 r('X3', '\\label{fisS3}', '=', '.\\eea', ('~cn^2(C\\xi|m)', '\\cn '), ('~sn^2(C\\xi|m)', '\\sn ')), r('D3', '($\\hat{C}_2=0$), and', 'D=', ',\\h'), r('n3', '($\\hat{C}_2=0$), and', 'n=', '.\\eea'),
 r('gu_0', '\\label{uvexp}', '&&u_0=', ',\\h'), r('gv_0', '\\label{uvexp}', 'v_0=', '\\\\\n'), r('gu_1', '\\label{uvexp}', '&&u_1=', '\n\\\\  &&v_1', ('~&&\\h\\h', '')), r('gv_1', '\\label{uvexp}', '&&v_1=', '\n\\\\  &&u_2', ('~&&\\h\\h', '')), r('gu_2', '\\label{uvexp}', '&&u_2=', '\n\\\\'), r('gv_2', '\\label{uvexp}', '&&v_2=', '.\\eea'), r('geps', 'expansion for $\\mathcal{J}_1$ to be', '\\epsilon=', '.\\eea'),
 r('v_0', '\\mathcal{J}_1$\nand $\\mathcal{J}_2$ should be finite', 'v_0=', ',\\h'), r('u_0', '\\mathcal{J}_1$\nand $\\mathcal{J}_2$ should be finite', 'u_0=', ','), r('v_1', '\\mathcal{J}_1$\nand $\\mathcal{J}_2$ should be finite', '&&v_1=', ',\n\\\\'), r('v_2', '\\mathcal{J}_1$\nand $\\mathcal{J}_2$ should be finite', 'v_2=', ',\\\\'),
 r('u_1', '\\mathcal{J}_1$\nand $\\mathcal{J}_2$ should be finite', 'u_1=', ',\\h'), r('u_2', '\\mathcal{J}_1$\nand $\\mathcal{J}_2$ should be finite', 'u_2=', '. \\eea'), r('eps', 'can be obtained from $\\Delta\\varphi_1$', '\\epsilon=', '.\\eea'),
 *ELL, *KX('g', '\\tilde{A}^2>\\beta^2$ are'), *KX('', '\\tilde{A}^2<\\beta^2$ are given by')]
