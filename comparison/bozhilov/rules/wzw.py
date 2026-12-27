"""Rules for arXiv:1204.1322, the three-point function in Euclidean AdS3 (plain TeX). haa, hbb, hcc, hs = eta_{23}^1, eta_{13}^2, eta_{12}^3, eta_{123}; phz, phb = the
derivatives of phi by z and z-bar, Ymz, Ybz, Ymb for gamma, gamma-bar; Ym, Yb = gamma, gamma-bar; Gv, Gy = G(w,y) and its y-derivative; wu, um, uw = w - u, u - 1, u - w; Nn = N_WZW;
Fo, Fs, Fa .. Fc, Fx .. Fz = F(0), F(eta_123), F(eta_123 - 2 eta_i), F(2 eta_i). The points are real and ordered, so that |z_ij| = z_ij."""
ETA = [('~\\eta_{12}^3', '\\hcc '), ('~\\eta_{23}^1', '\\haa '), ('~\\eta_{13}^2', '\\hbb '), ('~\\eta_{123}', '\\hs '), ('?\\et ', '\\eta '), ('?\\et\\', '\\eta\\')]
G = [('?\\(', '('), ('?\\)', ')'), ('?\\cr', ' '), ('?\\!', ''), ('?\\a', '\\alpha'), ('?\\g(', '\\gq('), ('?B(', '\\Bt('), ('?\\ho', '{1\\over 2}'), ('?|', '')] + ETA + [('#over', ''), ('?w-u', '\\wu '), ('?(u-1)', '\\um '), ('?u-w', '\\uw ')]
FL = [('~\\pd_z\\phi', '\\phz '), ('~\\pd_{\\bz}\\phi', '\\phb '), ('~\\pd_z\\bg', '\\Ybz '), ('~\\pd_z\\bar{\\g}', '\\Ybz '), ('~\\pd_z\\g', '\\Ymz '), ('~\\pd_{\\bz}\\g', '\\Ymb '), ('?|\\g|^2', '\\Ym\\Yb '), ('?\\bar{\\g}', '\\Yb '), ('?\\bg', '\\Yb '), ('?\\g', '\\Ym ')]
FF = [('?\\sum_i', '\\sum_{i=1}^{3}'), ('#sums', ''), ('~F(\\eta_{123}-2\\eta_1)', '\\Fa '), ('~F(\\eta_{123}-2\\eta_2)', '\\Fb '), ('~F(\\eta_{123}-2\\eta_3)', '\\Fc '), ('~F(2\\eta_1)', '\\Fx '), ('~F(2\\eta_2)', '\\Fy '), ('~F(2\\eta_3)', '\\Fz '), ('~F(\\eta_{123})', '\\Fs '), ('~F(0)', '\\Fo ')]
def r(name, after, start, end, *more): return (name, after, start, end, list(more) + G)
GV = [('~\\pd_yG(w,y)', '\\Gy '), ('~G(w,y)', '\\Gv ')]
AS = '\\log | {z_{13}  z_{12} \\over  z_{23} }|^2', '\\log((\\frac{z_{13}  z_{12} }{  z_{23} })^2)'
RULES = {'1204.1322': [
 r('g11', '\\eqn\\param', '= \\pmatrix{', '& e^{\\phi}\\g', *FL), r('g12', '\\eqn\\param', '|\\g|^2e^{\\phi}& ', ' \\cr', *FL), r('ds2', 'ds^2=', 'd g )^2=', '\\,.', ('?d\\phi^2', '\\dph^2'), ('?d\\g\\,d\\bar{\\g}', '\\dYm\\dYb ')),
 r('S', '\\eqn\\clasact', 'd^2 z', '\\,.', *FL), r('e1', '\\eqn\\eqm', '=', '\\,,', *FL),
 r('J11', '\\eqn\\chcur', 'k\\, \\pmatrix{', '&', *FL), r('J12', '\\eqn\\chcur', 'e^{2\\phi} &', '\\cr', *FL), r('J21', '\\eqn\\chcur', '+\\pd_z \\g \\cr', '&', *FL), r('J22', '\\eqn\\chcur', '\\pd_z\\bg e^{2\\phi}  &', '} =J^a', *FL),
 r('V', '\\eqn\\vert', '\\bar x)=', '=  (1', ('|\\g-x|^2', '(\\Ym-x)(\\Yb-\\xb )'), *FL),
 r('su1', '\\eqn\\sudim', '(j)=', '=\\a'), r('su2', '\\eqn\\sudim', '(j+1)=', '=\\delta^L'), r('su3', '\\eqn\\sudim', '=\\delta^L(\\a)', '\\,.', ('-\\a/b', '\\a(b+1/b-\\a)-\\a/b')),
 r('ad2', '\\eqn\\adst', '&\\sim', 'C_L', ('\\a_{123}', '\\Al ')), r('hv', '\\eqn\\heav', '\\to', '\\,.'),
 r('qs', '\\eqn\\quasit', '\\cr\n=', '\\,.', ('\\log \\nu(b)', '\\log(\\nu)'), ('\\sum_i (F(\\eta_{123}-2\\eta_i)- F(2\\eta_i))', '\\sum_i F(\\eta_{123}-2\\eta_i)- \\sum_i F(2\\eta_i)'), *FF),
 r('li', '\\eqn\\light', '\\to', '\n}', ('\\Gamma(\\sigma )', '\\Gamma(\\sigma)')),
 r('T2', '\\eqn\\tem', '&= ', '= \n: (\\pd_z w)', ('h_{13}^2', '\\hd ')), r('h', '\\eqn\\formdim', 'h_i=', '=\\lim', ('\\eta_i', '\\eta')), r('w', '\\eqn\\formdim', 'w= ', '\\,.'), r('y', '\\eqn\\prefa', 'y= ', '\\,.'),
 r('kz', '\\eqn\\kz{', '&=', '\\,.\n}}', ('({(y-w)^2\\over w(w-1)} -1)', '({(y-w)^2\\over w(w-1)} -1)'), *GV),
 r('m11', '\\eqn\\maf{{d\\over d w} \\, G(w)', '\\pmatrix{&', '&'), r('m12', '\\eqn\\maf{{d\\over d w} \\, G(w)', '\\eta_3\\over w-1}&', '\\cr'), r('m21', '\\eqn\\maf{{d\\over d w} \\, G(w)', '\\cr\n&', '&-('), r('m22', '\\eqn\\maf{{d\\over d w} \\, G(w)', 'w(w-1)} &', '}G(w)'),
 r('b12', '\\eqn\\maf{{d\\over d w}  G^{\\rm gau}', '&0&', '\\cr'), r('b21', '\\eqn\\maf{{d\\over d w}  G^{\\rm gau}', '\\cr\n&', '&0}', ('\\hat{T}_L(w)', '\\Tw ')),
 r('Vf', '\\eqn\\ffbb', 'V(z,x;z_i,x_i)', '\\,, \n}}', ('=', ''), ('|x-x_2|^2', '(x-x_2)^2'), ('|N_{WZW}}', '\\Nn }'), ('N_{WZW}^2', '\\Nn^2'), ('|G^{(+)}(w,y)|^2', '\\Gp\\Gq '), ('|G^{(-)}(w,y)|^2', '\\Gm\\Gn ')),
 r('Gp0', '\\eqn\\solwz', '\\({}_2F_1', '-(y-w)', ('(\\eta_{13}', '{}_2F_1(\\eta_{13}')), r('Gp2', '\\eqn\\solwz', '2\\eta_1;w)', '\\)', ('-(y-w)', '-')), r('Pp', '\\eqn\\solwz', 'G^{(+)}(w,y) =', '\\times'),
 r('Ip', '\\eqn\\solwz', '&= ', ' \\int_1'), r('ip', '\\eqn\\solwz', 'du\\,', '\\cr'), r('Pm', 'G^{(-)}(w,y) \n = w^{1', '= ', '\\times\n \\cr'),
 r('Gm0', '\\eqn\\solwz', '\\times\n \\cr\n  &\\(', '+ {y-w'), r('Gm2', '\\eqn\\solwz', '2-2\\eta_1;w) + ', '\\)', ('y-w', '1')), r('Im', '\\eqn\\solwz', '1-2\\eta_1;w)\\)  \\cr\n &= ', ' \n \\int_0'), r('im', '\\eqn\\solwz', '\\int_0^w du\\,', '\n}}'),
 r('N2', '\\eqn\\Nwzw', '{N^2_{WZW}}= ', '=-{'),
 r('u1', '\\eqn\\newdef', 'u_1^{(\\pm)}(w,x;x_i)=', '(G_0', ('(N_{WZW})^{\\pm \\ho}', '\\Np ')), r('g1', '\\eqn\\newdef', '^{\\pm \\ho}}', '\n\\cr', ('G_0^{(\\pm)}(w)', '\\Go '), ('G_2^{(\\pm)}(w)', '\\Gt ')), r('p2', '\\eqn\\newdef', '\\psi_2^{(\\pm)}&=', 'u_2'),
 r('u2', '\\eqn\\newdef', '& \\Rightarrow u_2^{(\\pm)}(w,x;x_i)=', 'G_2', ('(N_{WZW})^{\\pm \\ho}', '\\Np ')),
 r('a1', '\\eqn\\ftpl', '\\sim  u_1^{(+)}\n\\sim', '\\,,', ('N_{WZW}', '\\Nn ')), r('a2', '\\eqn\\stpl', ')u_2^{(+)}\n\\sim', '\\,.', ('N_{WZW}', '\\Nn ')), r('a3', '\\eqn\\lead', ')u_2^{(-)}\n\\sim', '\\,,', ('N_{WZW}', '\\Nn ')), r('a4', '\\eqn\\ftmn', 'u_1^{(-)}\n \\sim', '\\,.', ('N_{WZW}', '\\Nn ')),
 r('ph', '\\eqn\\adda', '\\sim  -', '\n+', ('2\\eta_1', '-2\\eta_1'), ('\\log|z-z_1|^2', '\\log((z-z_1)^2)')),
 r('X1', '\\eqn\\Xone', 'X_1=', '\\,.', AS, ('\\log |{x_{13} x_{12}\\over x_{23}}|^2', '\\log((\\frac{x_{13} x_{12}}{x_{23}})^2)'), ('\\log {', '\\log{ {'), ('\\g(2\\eta_1)^2}', '\\g(2\\eta_1)^2}}')),
 r('Sz', '\\eqn\\systs', '\\sum_{i\\ne j\\ne k\\ne i}(', '-', ('\\log |z_{ij}|^2', '\\lz '), ('\\d_{ij}^k', '\\dl ')), r('Sx', '\\eqn\\systs', '\\log |z_{ij}|^2', ')\\cr', ('\\log |x_{ij}|^2', '\\lx '), ('j_{ij}^k', '\\jl ')),
 r('SF', '\\eqn\\systs', '{1\\over b^2}', ')\\,, \n}}', ('(F', 'F'), *FF), r('dl', '\\eqn\\defdi', '\\delta_i  \n=', '\\,', ('\\eta_i', '\\eta')), r('jl', '\\eqn\\defdi', 'j_i=', '\\,.', ('\\eta_i', '\\eta')),
 r('cc', '\\eqn\\fin', 'C^{(cl)}(\\eta_1,\\eta_2,\\eta_3)\n', '\\,.', *[('%s_{%s}|^{2%s_{%s}^%s' % (v, p, e, p, k), '%s_{%s}|^{2\\%s%s' % (v, p, n, q)) for v, e, n in (('z', '\\d', 'dd'), ('x', 'j', 'jj')) for p, k, q in (('13', '2', 'b '), ('12', '3', 'c '), ('23', '1', 'a '))])]}
