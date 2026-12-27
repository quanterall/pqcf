"""Rules for hep-th/0503026: strings with a 2-form field in a background with Killing vectors. Tensors (einstein.py): gam_mn = gamma^{mn}, La_{mu m} = Lambda^mu_m, gi = (g^{-1})^{mu nu},
Gl_LMN = Gamma_{L,MN}, Gu_KMN = Gamma^K_{MN}, Hh = H, Pm = P_mu or the other momentum P^1_mu, Xm_{N n} = d_n X^N, Dd_K = the divergence in (2.2), Ae, Uu = the effective potentials, dAe, dU their derivatives
(the first index is that of the derivative), Gh = the connection of h_ab. The upper signs are taken."""
E = '.\\ea'
def pot(s): return [('~\\p_a\\mathcal{U}' + s, '\\dU_{a}'), ('~2\\p_{[a}\\mathcal{A}' + s + '_{b]}', '(\\dAe_{ab}-\\dAe_{ba})'), ('~2\\p_{[a}\\mathcal{A}' + s + '_{N]}', '(\\dAe_{aN}-\\dAe_{Na})'), ('~\\mathcal{A}' + s + '_', '\\Ae_')] + ([('~\\mathcal{U}' + s, '\\Uu ')] if s else [])
G = [('~\\right.+\\\\\\nl\\left.+', '\\right.+'), ('~+\\right.\\\\\\nl+\\left.', '+\\right.'), ('?\\left.\\right.', ''), ('?\\nl', ''), ('?\\h', ''), ('?\\pm', '+')] + \
    [('~\\mathcal{A}_a^{\\bf{h}}', '\\Ae_a')] + pot('^{\\bf{h}}') + pot('^{\\rm{h}}') + pot('^{\\bf{g}}') + pot('^{s}') + pot('') + [('~\\mathcal{U}', '\\Uu '), ('~\\Gamma^{\\bf{h}}_{', '\\Gh_{'), ('~\\Gamma^K_{MN}', '\\Gu_{KMN}'), ('?\\Gamma_{', '\\Gl_{'), ('?H_{', '\\Hh_{'),
     ('~\\gamma^{', '\\gam_{'), ('~\\Lambda_', '\\Lambda_'), ('~\\Lambda^', '\\Lambda^'), ('~\\mathcal{P}_', '\\Pm_'), ('?P_', '\\Pm_'), ('~\\p_mX^M', '\\Xm_{Mm}'), ('~\\p_nX^N', '\\Xm_{Nn}'), ('~\\p_1X^N', '\\Xm_{N1}'), ('~\\p_0X^N', '\\Xm_{N0}')]
def r(name, after, start, end, *more, v=''): return (name, after, start, end, list(more) + G + [('#ein', v)])
def ind(name, vals, *a): return [r(name + '_' + v, *a, v=v) for v in vals.split()]
D = [('^{kl}', '^{00}'), ('^{km}', '^{0m}'), ('^{ln}', '^{0n}'), ('G_{mn}', 'G_{mn}')]
A1 = [('?g_{aa}', 'g_{11}'), ('?h_{aa}', 'h_{11}'), ('?g_{\\nu a}', 'g_{\\nu 1}')]
def st(lab, V, S): return (lab, '\\label{%s}' % lab, '\\label{%s}' % lab, '= 0', [('\\frac{d}{d\\tau}(g_{aa}\\dot{Y}^a)^2', '\\dhh '), ('\\p_a\\left(g_{aa}\n\\mathcal{U}\\right)', '\\dhV '), ('\\sum_{b\\ne a}', ''), ('\\p_a\\left(\\frac{g_{aa}}{g_{bb}}\\right)', '\\dgk '), ('4g_{aa}\\p_{[a}\\mathcal{A}_{b]}', '2\\cu g_{aa}'), ('\\dot{Y}^a', '\\ya '), ('\\dot{Y}^b', '\\yb '), ('?\\nl', '')])
t, s = '\\label{tl}', '\\label{gfs}'
RULES = {'hep-th/0503026': [
 *ind('em', 'L0 L1', '\\label{em}', '&&', '\\\\\n\\nl', ('\\p_m\\left(\\sqrt{-\\gamma}\\gamma^{mn}\\p_nX^K\\right)', '\\Dd_{K}')), *ind('er', 'L0 L1', '\\label{em}', '&&=', ',\\ea', ('\\epsilon^{mn}', '\\eps_{mn}')),
 *[r('oc%s%s' % (k, l), '\\label{oc}', '\\Rightarrow', '=0', ('^{kl}', '^{%s%s}' % (k, l)), ('^{km}', '^{%sm}' % k), ('^{ln}', '^{%sn}' % l)) for k, l in ('00', '11')],
 # tau-dependent, Y^mu = 0
 r('LA', '\\label{LRa}', '=', ';\\ea'), r('G00', '\\label{imtLA}', 'G_{00}=', ',\\\\'), r('G01', '\\label{imtLA}', 'G_{01}=', ',\\h'), r('G11', '\\label{imtLA}', 'G_{11}=', ';\\ea'), r('B01', '\\label{imtLA}', 'B_{01} =', ',\\ea'),
 r('a0', '\\label{a0}', '&&', '=0'), r('a1', '\\label{a1}', '&&', '=0'), *ind('aeml', 'L0 L1', '\\label{aem}', '&&', '\\\\'), *ind('aemr', 'L0 L1', '\\label{aem}', '&&=', E),
 *ind('PLg', 'L0 L1', '\\label{aem}', 'X^L)} =', '. \\ea'), *ind('PL', 'L0 L1', 'For our ansatz, they take the form:', 'P_L =', E), *ind('cm', 'mu0 mu3', '\\label{cm}', '\\label{cm}', ' ='),
 r('U', '\\label{sp}', 'U}=', E), *ind('A', 'a1 a2', '\\label{gf}', '_a=', E), *ind('feml', 'a1 a2', '\\label{fem}', '\\label{fem}', '='), *ind('femr', 'a1 a2', '\\label{fem}', '=', E),
 r('Lred', '\\mathcal{L}^{A}_{red}(\\tau) =', '=', E), r('ocs', '\\label{ocs}', 'd\nx ', E, *A1), st('st', 0, 0),
 r('lc0', t, '\\ba\\nl\n&&', '=0,'), r('lc1', t, '=0,\\\\ \\nl\n&&', '=0;'), *ind('leml', 'L0 L1', t, '=0;\\ea \\ba\\nl &&', '= 2 \\lambda^0 T'), *ind('lemr', 'L0 L1', t, '\\Gamma_{L,\\mu\\nu}=', ';\\ea'),
 *ind('lcm', 'mu0 mu3', t, '\\nu}\\right);\\ea \\ba\\nl', '= 2\\lambda^0P'), r('lU', t, '\\mathcal{U}^{\\lambda}=', ',\\\\ \\nl &&\\mathcal{A}'), *ind('lA', 'a1 a2', t, '\\mathcal{A}^{\\lambda}_a\n=', E),
 # Y^mu /= 0
 r('gLA', '\\mathcal{L}^{GA}(\\tau) =', '=', ';\\ea'), r('gG00', '\\label{imga}', 'G_{00}=', ',\\\\'), r('gG01', '\\label{imga}', 'G_{01}=', ',\\h'), r('gG11', '\\label{imga}', 'G_{11}=', ';\\ea'), r('gB01', '\\label{imga}', 'B_{01} =', ',\\ea'),
 r('ga0', '\\label{mga0}', '&&', '=0'), r('ga1', '\\label{mga1}', '&&', '=0'), *ind('gaeml', 'L0 L1', '\\label{mgaem}', '\\label{mgaem}', '= \\\\'), *ind('gaemr', 'L0 L1', '\\label{mgaem}', '\\nl =', ' .\\ea'),
 *ind('gcm', 'mu0 mu3', '\\label{mgcm}', '\\label{mgcm}', ' = -\\frac{P'), *ind('mml', 'a1 a2', '\\label{mgmem}', '&&', ' = '), *ind('mmr', 'a1 a2', '\\label{mgmem}', ' = ', ',\\\\'), *ind('gA', 'N0 N3 N4 N1 N2', '\\label{mggm}', '_N=', ' \\ea'),
 *ind('muc', 'mu0 mu3', '\\label{muc}', '\\dot{Y}^\\mu =', E), *ind('hel', 'a1 a2', '\\label{mgemf}', '&&', ' = '), *ind('her', 'a1 a2', '\\label{mgemf}', ' = ', ',\\\\'), *ind('h', 'a1b1 a1b2 a2b2', '\\label{mgecf}', 'h_{ab} =', E),
 r('Uh', '\\label{mgecf}', '\\mathcal{U}^{\\bf{h}}=', ',\n\\\\ \\nl &&\\mathcal{A}'), *ind('Ah', 'a1 a2', '\\label{mgecf}', '\\mathcal{A}^{\\bf{h}}_{a}=', ' .\\ea'),
 r('gLred', '\\mathcal{L}^{GA}_{red}(\\tau) =', '=', E, ('\\frac{d}{d\\tau}P_\\mu\\left(Y^\\mu+\\Lambda_0^\\mu \\tau\\right)', 'P_\\mu(\\dot{Y}^\\mu+\\Lambda_0^\\mu)')), r('gocs', '\\label{mgocs}', 'd x\n', E, *A1),
 *ind('X', 'mu0 mu3', '\\label{X}', '\\int_ {X_0^a}^ {X^a}', ' d x', *A1), r('lUh', '\\label{X}', '\\mathcal{U}^{h,\\lambda}=', ', \\\\'), *ind('lAh', 'a1 a2', '\\label{X}', '\\mathcal{A}_{a}^{h,\\lambda} =', '. \\ea'),
 # sigma-dependent, Z^mu = 0
 r('sLA', '\\label{La}', '=', ',\\ea'), r('sG00', '\\label{La}', 'G_{00}=', ',\\h'), r('sG01', '\\label{La}', 'G_{01}=', ',\\\\'), r('sG11', '\\label{La}', 'G_{11}=', ' ;\\ea'), r('sB01', '\\label{La}', 'B_{01}=', ';\\ea'),
 r('sa0', '\\label{a0s}', '&&', '=0'), r('sa1', '\\label{a1s}', '&&', '=0'), *ind('saeml', 'L0 L1', '\\label{aems}', '&&', '\\\\'), *ind('saemr', 'L0 L1', '\\label{aems}', '&&=', E),
 *ind('sPL', 'L0 L1', 'For our case,\nthey take the form:', 'P_L =', E), *ind('cmla', 'mu0 mu3', '\\label{cmla}', '=', ',\\hspace'), *ind('pMg', 'M0 M1', '\\label{emmu}', '&&\\mathcal{P}_M\n\\equiv', '\\\\', ('\\frac{\\p \\mathcal{L}^P}{\\p (\\p_1 X^M)} =', '')), *ind('pM', 'M0 M1', '\\label{pM}', '&&=', E),
 *ind('cq', 'mu0 mu3', '\\label{cq}', '\\label{cq}', ' =\n'), r('Us', '\\label{sps}', '^{s}=', E), *ind('As', 'a1 a2', '\\label{gfs}', '_a=', E), *ind('sfeml', 'a1 a2', '\\label{fems}', '\\label{fems}', ' =\n'), *ind('sfemr', 'a1 a2', '\\label{fems}', ' =\n', E),
 r('sLred', '\\mathcal{L}_{red}^{A}(\\sigma) =', '=', E), r('socs', '\\sigma\\left(X^a\\right)=\\sigma_0', '\\int_{X_0^a}^{X^a}', 'dx', *A1),
 r('Sl', 'S_\\lambda =', '\\Bigl\\{', '\\Bigr\\}', ('\\Bigl[', '['), ('\\Bigr]', ']'), ('G_{00}', '\\Gzz '), ('?G_{01}', '\\Gzo '), ('?G_{11}', '\\Goo '), ('B_{01}', '\\Bzo ')),
 r('slc0', 'S_\\lambda =', '&&', '=0,'), r('slc1', 'S_\\lambda =', '=0,\\\\\n\\nl &&', '=0;'), *ind('sleml', 'L0 L1', 'S_\\lambda =', '=0;\\ea \\ba\\nl\n&&', '\n=-'), *ind('slemr', 'L0 L1', 'S_\\lambda =', '\\Gamma_{L,\\mu\\nu}\n=', E),
 *ind('slP', 'mu0 mu3', 'S_\\lambda =', '&&P_\\mu(\\s)\n=', ',\\\\'), *ind('slQ', 'mu0 mu3', 'S_\\lambda =', '&&\\mathcal{P}_{\\mu} =', E), r('lUs', 'S_\\lambda =', '\\mathcal{U}^{s,\\lambda} =', ',\\\\ \\nl &&\\mathcal{A}'), *ind('lAs', 'a1 a2', 'S_\\lambda =', '\\mathcal{A}^{s,\\lambda}_a =', E),
 # Z^mu /= 0
 r('zG01', '\\label{imgas}', 'G_{01}=', ',\\\\'), r('zG11', '\\label{imgas}', 'G_{11}=', ' ;\\ea'), r('zB01', '\\label{imgas}', 'B_{01}=', ';\\ea'), r('zLA', '\\label{imgas}', '\\mathcal{L}^{GA}(\\sigma) =', ';\\ea'),
 r('za0', '\\label{mga0s}', '&&', '=0'), r('za1', '\\label{mga1s}', '&&', '=0'), *ind('zaeml', 'L0 L1', '\\label{mgaems}', '\\label{mgaems}', '= \\\\'), *ind('zaemr', 'L0 L1', '\\label{mgaems}', '\\nl =', ' .\\ea'),
 *ind('zcm', 'L0 L1', '\\label{mgcms}', '&&', ' =\n'), *ind('zcq', 'L0 L1', '\\label{mgcq}', '&&', ' =\n'), *ind('mucs', 'mu0 mu3', '\\label{mucs}', "Z'^\\mu =", E),
 *ind('zel', 'a1 a2', '\\label{mgemfs}', '&&', ' = '), *ind('zer', 'a1 a2', '\\label{mgemfs}', ' = ', ',\\\\'), r('Ug', '\\label{mgecfs}', '&&\\mathcal{U}^{\\bf{g}}=', ',\n\\\\'), *ind('Ag', 'a1 a2', '\\label{mgecfs}', '\\mathcal{A}^{\\bf{g}}_{a}=', ' .\\ea'),
 r('zLred', '\\mathcal{L}_{red}^{GA}(\\sigma)', '=', E, ('\\frac{d}{d\\s}\\mathcal{P}_{\\mu}\\left(Z^\\mu +\n\\Lambda_1^{\\mu}\\s\\right)', "\\mathcal{P}_\\mu(Z'^\\mu+\\Lambda_1^\\mu)")), r('zocs', '\\label{mgocss}', 'd x\n', E, *A1),
 *ind('Xs', 'mu0 mu3', '\\label{Xs}', '\\int_ {X_0^a}^ {X^a}\n', '\nd x', *A1), *ind('aX', 'mu0 mu3', '\\label{aX}', '\\int_{\\s_0}^{\\s}', '\nd\\s', *A1), *ind('cmcq', 'mu0 mu3', '\\label{cmcq}', '&&P_\\mu(\\s)=', E),
 r('lUg', '\\label{cmcq}', '\\mathcal{U}^{\\bf{g}} =', ',\n\\\\'), *ind('lAg', 'a1 a2', '\\label{cmcq}', '\\mathcal{A}^{\\bf{g}}_{a}=', ' .\\ea'),
 *ind('X0', 'mu0 mu3', '_{T=0} = X_0^\\mu', '\\int_ {X_0^a}^ {X^a}', ' d x', ('_{T=0}', ''), *A1)]}
