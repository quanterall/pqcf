"""Rules for hep-th/0211181 and hep-th/0206253: probe p-branes and Dp-branes. PRE strips the layout, FLAT the white space. conv() writes the tensors for einstein.expand (no norm()): La_{mu i} = Lambda^mu_i,
lambda_i, ka_i = kappa^i, Yd_N = the velocities, Bp_M = b_{M mu nu} La^mu_1 La^nu_2 or the same with c, bt_MN = the 2-form, Fo_mn = the constant F_mn, gi = the inverse of g_{mu nu}, Gw_mn = the induced
metric, Gj = the inverse of its spatial part, Gi of the whole. In static gauge the brane indices i, j are the coordinates U, W = 3, 4. T, V, En are the tension, volume and energy for both kinds of branes,
ePh = exp(a Phi_0), pA = pi alpha'. The letters m, n of the rotated gauge in hep-th/0206253 are mu, nu here."""
import re
FLAT = True
def PRE(t):
    for a in ('\\nl', '\\right', '\\Bigl', '\\Bigr', '\\bigl', '\\bigr', '\\\\', '&'): t = re.sub(re.escape(a) + r'(?![a-z])' if a[1:].isalpha() else re.escape(a), ' ', t)
    return re.sub(r'\\left(?![a-z])', '', t)
GR = {'\\mu': 'mu', '\\nu': 'nu', '\\rho': 'rho', '\\la': 'lambda', '\\lambda': 'lambda'}
def conv(static=False, rot=False):
    def f(s):
        s = re.sub(r'\\La(?![a-zA-Z])', r'\\Lambda', s); s = re.sub(r'\\la(?![a-zA-Z])', r'\\lambda', s)
        s = re.sub(r'\^ (?=\\)', '^', s); s = re.sub(r'(\^\w)(?=[a-z])', r'\1 ', s); s = re.sub(r'\\Lambda_(\w)\s*\^\{(\\\w+|\w)\}', r'\\Lambda_\1^\2 ', s)
        s = re.sub(r"\(X\s*\)|\(Y\^a\s*\)", '', s); s = re.sub(r'\\mathbf\{(\w)\}', r'\1', s)
        s = re.sub(r"\\pi\s*\\alpha'", r' \\pA ', s); s = re.sub(r'e\^\{-a\\Phi(_0)?\}', r' \\eMi ', s); s = re.sub(r'e\^\{a\\Phi(_0)?\}', r' \\ePh ', s)
        s = re.sub(r'T_p\^2|T\^2_p', ' T^2 ', s); s = re.sub(r'T_\{D_?p\}|T_[pD](?![a-z])', ' T ', s); s = re.sub(r'V_\{Dp\}|V_p', ' V ', s); s = re.sub(r'E_\{Dp\}|E_p|(?<![a-zA-Z\\])E(?![a-zA-Z_])', r' \\En ', s)
        s = re.sub(r'([bBcC])_\{(\\mu|\\nu|\\rho|\w)\s*1\\ldots p\}', r' \\Bp_{\2}', s); s = re.sub(r'(?<![a-zA-Z\\])[BC]_\{?([amn])\}?(?![a-zA-Z\\_])', r' \\Bp_{\1}', s)
        s = re.sub(r'(?<![a-zA-Z\\])[bc]_\{M_0\\ldots M_p\}\s*\\p_0\s*X\^\{M_0\}\\ldots\\p_p\s*X\^\{M_p\}', r' \\Wz ', s)
        s = re.sub(r'(?<![a-zA-Z\\])b_\{', r' \\bt_{', s); s = re.sub(r'F(\^o)?_\{', r' \\Fo_{', s)
        s = re.sub(r'\\dot\{([YX])\^\{?(\\\w+|\w)\}?\}|\\dot\{[YX]\}\^\{?(\\\w+|\w)\}?', lambda m: r' \Yd_{%s}' % (m[2] or m[3]), s); s = re.sub(r'\\ddot\{([YX])\^(\\\w+|\w)\}|\\ddot\{[YX]\}\^(\\\w+|\w)', lambda m: r' \Yq_{%s}' % (m[2] or m[3]), s)
        s = re.sub(r'\(g\^\{-1\}\s*\)\^\{', r' \\gi_{', s); s = re.sub(r'\(G\^\{-1\}\s*\)\^\{', r' \\Gj_{', s); s = re.sub(r'\\Gamma(?:\^\{\\bf\{h\}\})?_\{(\w),(\\?\w+?)\s*(\w)\}', r' \\Gl_{\1 \2 \3}', s)
        s = re.sub(r'\\Lambda_(\w)\s*\^(\\\w+|\w)', r' \\La_{\2 \1}', s); s = re.sub(r'\\Lambda\^(\\\w+|\w)\s*_(\w)', r' \\La_{\1 \2}', s)
        s = re.sub(r'\\lambda\^(\{0\}|0)', r' \\lz ', s); s = re.sub(r'\^\{([ijkl]|\\\w+)\}', r'^\1 ', s); s = re.sub(r'\\lambda\^([ijkl])', r' \\la_{\1}', s); s = re.sub(r'\\kappa\^([ijkl])', r' \\ka_{\1}', s)
        def ix(m):
            b, i = m[1], re.findall(r'\\[a-z]+|\w', m[2])
            if static: i = [{'i': 'U', 'j': 'W'}.get(x, x) for x in i]
            if rot and b in ('g', '\\La', '\\bt', '\\Bp', '\\dAe'): i = [{'m': '\\mu', 'n': '\\nu'}.get(x, x) for x in i]
            return ' %s_{%s}' % (b, ' '.join(i))
        s = re.sub(r'(\\?[a-zA-Z]+)_\{([^{}]*)\}', ix, s); return s
    return f
def r(n, after, start, end, *more, v='', st=False, rot=False): return (n, after, start, end, list(more) + [('#fn', conv(st, rot)), ('#idx', v)])
E = '\\ea'
def eom(U, A): return [('=\\frac{1}{2}\\p_a \\mathcal{%s}' % U, '-(\\frac{1}{2}\\dU_{a}'), ('2\\p_{[a}\\mathcal{A}%s_{b]}\\dot{Y}^b' % A if A.endswith('}') and A.startswith('^{A') or A == '^{DA}' else '2\\p_{[a}\\mathcal{A}_{b]}%s\\dot{Y^b}' % A, '(\\dAe_{ab}-\\dAe_{ba})\\dot{Y}^b)')]
def EQ(b='0'): return ('=' + b, '-' + b if b != '0' else '')
def both(n, *a, **k): return [r(n + '1', *a, v='a1', **k), r(n + '2', *a, v='a2', **k)]
WZN = ('b_{MM_1\\ldots M_p}', '1')
Q = [ # ------------------------------------------------ hep-th/0211181, Section 2
 r('dc', 'label{dc}', '}', '\\ea', ('=(p-1)', '-(p-1)'), ('p', '2'), ('\\gamma^{kl}\\gamma^{mn}', '\\Gi_{01}\\Gi_{PQ}'), ('\\gamma^{km}\\gamma^{ln}', '\\Gi_{0P}\\Gi_{1Q}'), ('G_{mn}', '\\Gw_{PQ}'), ('\\gamma^{kl}', '\\Gi_{01}')),
 r('Png', 'following from (\\ref{nga})', 'P_M(\\xi)=', E, ('\\sqrt{-G}G^{0n}\\p_nX^N', '\\sqrt{-\\dG}\\Gi_{0P}\\Xm_{NP}'), ('\\p_1X^{M_1}\\ldots\\p_pX^{M_p}b_{MM_1\\ldots M_p}', '\\Dm_{M}'), v='M=0'),
 r('C0', 'satisfy the constraints', '\\equiv ', '=0', ('GG^{00}', '\\dG \\Gi_{00}'), ('(-1)^pD_{1\\ldots p M}', '\\Dm_{M}'), ('D_{N1\\ldots p}', '\\Dm_{N}'), ('D_{M1\\ldots p}', '\\Dm_{M}'), ('P_MP_N', '\\Pm_{M}\\Pm_{N}'), ('P_N', '\\Pm_{N}'), ('g^{MN}', '\\gI_{MN}')),
 r('nm', 'explicit expressions for $P_M$', 'P_M =', E, ('(\\p_0-\\lambda^j\\p_j )X^N', '\\Dx_{N}'), ('D_{M1\\ldots p}', '\\Dm_{M}'), v='M=0'),
 r('La1', 'label{oa}', 'xi \\{', '\\} =', ('(\\p_0-\\lambda^i\\p_i ) X^M(\\p_0-\\lambda^j\\p_j )X^N', '\\Dx_{M}\\Dx_{N}'), ('GG^{00}', '\\dG \\Gi_{00}')),
 r('La2', 'label{oa}', '\\} = \\int d^{p+1}\\xi \\{', '\\},', ('GG^{00}', '\\dG \\Gi_{00}'), ('G_{00}', '\\Gw_{00}'), ('G_{0j}', '\\Gw_{0j}'), ('G_{ij}', '\\Gw_{ij}')),
 r('c0', 'label{pbic0}', '}', '=0', ('GG^{00}', '\\dG \\Gi_{00}'), ('G_{00}', '\\Gw_{00}'), ('G_{0j}', '\\Gw_{0j}'), ('G_{ij}', '\\Gw_{ij}')),
 r('cj', 'label{pbicj}', '}', '=0', ('G_{0j}', '\\Gw_{0j}'), ('G_{ij}', '\\Gw_{ij}'), v='j1'),
 r('il', 'label{il}', 'mathcal{L}_p=', E, ('-GG^{00}[G_{00}-G_{0i}(G^{-1} )^{ij}G_{j0} ]', '-\\dG \\Gi_{00}(\\Gw_{00}-\\Gw_{0i}\\Gj_{ij}\\Gw_{j0})')),
 r('sg1', 'label{sg}', 'GG^{00}=', '\\equiv', ('G_{ij}', '\\Gw_{ij}')),
 r('sg2', 'label{sg}', '\\h G=', ',\\ea', ('G_{00}-G_{0i}(G^{-1} )^{ij}G_{j0}', '\\Gw_{00}-\\Gw_{0i}\\Gj_{ij}\\Gw_{j0}'), ('\\mathbf{G}', '\\Gb')),
 r('Dc0', 'label{Dpbic0}', '}', '=0', ('G_{00}', '\\Gw_{00}'), ('G_{0j}', '\\Gw_{0j}'), ('G_{ij}', '\\Gw_{ij}'), ('\\mathbf{G}', '\\Gb'), ('\\mathcal{F}', '\\Bw')),
 r('Dcj', 'label{Dpbicj}', '}', '\\label', ('=\\kappa^i\\mathcal{F}_{ij}', '-\\kappa^i\\Bw_{ij}'), ('G_{0j}', '\\Gw_{0j}'), ('G_{ij}', '\\Gw_{ij}'), v='j1'),
 r('Dck', 'label{Dpbick}', '}', '.\\ea', ('=\\kappa^i G_{ij}', '-\\kappa^i\\Gw_{ij}'), ('\\mathcal{F}', '\\Bw'), v='j1'),
 r('Dc0p', "label{Dpbic0'}", '}', '=0', ('G_{00}', '\\Gw_{00}'), ('G_{0j}', '\\Gw_{0j}'), ('G_{ij}', '\\Gw_{ij}'), ('\\mathbf{G}', '\\Gb')),
 r('LD', 'label{oda}', '\\int d^{p+1}\\xi \\frac', ', \\mathcal{F}_{mn}', ('{e^{-a\\Phi}}{4\\lambda^0}', '\\frac{e^{-a\\Phi}}{4\\lambda^0}'), ('G_{00}', '\\Gw_{00}'), ('G_{0i}', '\\Gw_{0i}'), ('G_{ij}', '\\Gw_{ij}'), ('\\mathbf{G}', '\\Gb'), ('\\mathcal{F}', '\\Bw')),
 r('pbem', 'label{pbem}', '}', E, ('\\Di\\Dj X^N', '\\Dq_{N}'), ('\\p_i(\\mathbf{G}G^{ij}\\p_j X^N )', '\\Pb_{N}'), ('\\Di X^M \\Dj X^N', '\\Dx_{M}\\Dx_{N}'), ('\\mathbf{G}G^{ij}\\p_i X^M \\p_j X^N', '\\Gb \\Gj_{ij}\\Xm_{Mi}\\Xm_{Nj}'), ('=2\\la^0 T_p H^{\\mathbf{b}}_{LM_0\\ldots M_{p}}\\p_0 X^{M_0}\\ldots \\p_p X^{M_p}', '-2\\la^0 T_p \\Hl_{L}'), ('\\Gamma_{L,MN}', '\\Gl_{LMN}'), v='L=1'),
 r('Dpbem', 'following from (\\ref{oda}), are', '\\ba', E, ('\\Di\\Dj X^N', '\\Dq_{N}'), ('\\p_i(\\mathbf{G}G^{ij}\\p_j X^N )', '\\Pb_{N}'), ('\\p_i\\p_j X^N', '\\dK_{Nij}'), ('\\Di X^M \\Dj X^N', '\\Dx_{M}\\Dx_{N}'), ('\\label{Dpbem}', ''), ('\\mathbf{G}G^{ij}\\p_i X^M \\p_j X^N', '\\Gb \\Gj_{ij}\\Xm_{Mi}\\Xm_{Nj}'), ('\\p_i X^M\\p_j X^N', '\\Xm_{Mi}\\Xm_{Nj}'),
   ('=2\\la^0 T_{Dp}e^{a\\Phi_0} H^{\\mathbf{c}}_{LM_0\\ldots M_{p}}\\p_0 X^{M_0}\\ldots \\p_p X^{M_p} +H_{LMN}\\kappa^j\\Di X^M\\p_j X^N', '-(2\\la^0 T_{Dp}e^{a\\Phi_0}\\Hl_{L}+\\Hh_{LMN}\\kappa^j\\Dx_{M}\\Xm_{Nj})'), ('\\Gamma_{L,MN}', '\\Gl_{LMN}'), v='L=1'),
 # -------------------------------------------- Section 3: static gauge
 r('sL', 'label{osga}', 'L_p^{SG}(\\tau)=', E, st=True), r('sc0', 'label{c0s}', '}', '=0', st=True), r('sci', 'label{cis}', '}', '=0', st=True, v='U3'),
 r('sen', 'E_p=p^{SG}_a', 'conserved: \\ba', '= \\frac{4', st=True), r('sp0', 'label{p0}', '}', '=-', st=True), r('sP', 'label{gms}', 'P^{SG}_M =', E, st=True, v='M=1'),
 r('sU', 'label{ecs}', '\\mathcal{U}^{S}=', '.\\ea', st=True), r('sA', 'label{ems}', '\\mathcal{A}_{a}^{S}=', '.\\ea', st=True, v='a1'), r('sAy', 'label{ems}', '\\mathcal{A}_{a}^{S}=', '.\\ea', st=True, v='a2')] + \
 both('se', 'label{ems}', '}', ',\\ea', *eom('U}^{S', '^{S}'), st=True) + [
 r('sdL', 'reduced Lagrangian, obtained from (\\ref{oda}), is given by', 'L_{Dp}^{SG}(\\tau) =', '.\\ea', st=True), r('sdc0', "label{Dpbic0's}", '}', '=0', st=True), r('sdcj', 'label{Dpbicjs}', '}', ' b_{aj}', ('=2', '-2'), st=True, v='W3'),
 r('sdck', 'label{Dpbicjs}', ' b_{aj}', '.\\ea', ('\\dot{Y^a}+b_{0j}', 'b_{aj}\\dot{Y^a}+b_{0j}'), ("=-2\\pi", '+2\\pi'), st=True, v='W3'), r('sden', 'energy $E_{Dp}$ is conserved:', '\\ba', '= \\frac{4', st=True), r('sdp0', 'label{Dp0}', '}', '=-', st=True),
 r('sdP', 'label{Dgms}', 'P^{SG}_M =', E, st=True, v='M=1'), r('sdP0', 'label{Dgms}', 'P_0^{SG}=', '=constant', st=True), r('sdPi', 'label{Dgms}', 'P^{SG}_i=', '=constants', st=True, v='U3'),
 r('sdU', 'label{Decs}', '\\mathcal{U}^{DS}=', '.\\ea', st=True), r('sdA', 'label{Dems}', '\\mathcal{A}_{a}^{DS}=', '.\\ea', st=True, v='a1'), r('sdAy', 'label{Dems}', '\\mathcal{A}_{a}^{DS}=', '.\\ea', st=True, v='a2')] + \
 both('sde', 'label{Dems}', '}', ',\\ea', *eom('U}^{DS', '^{DS}'), st=True) + [
 # -------------------------------------------- linear gauges
 r('lL', 'label{olga}', 'L_p^{LG}(\\tau)=', ', \\h'), r('lc0', 'label{c0l}', '}', '=0', ('\\times', '')), r('lci', 'label{cil}', '}', '=0', v='i1'), r('len', 'E_p=p^{LG}_a', 'conserved: \\ba', '= \\frac{4'), r('lp0', 'label{p0l}', '}', '=-'),
 r('lP', 'label{gml}', 'P^{LG}_M =', '.\\ea', v='M=1'), r('lU', 'label{gml}', '\\mathcal{U}^{L}=', '.\\ea'), r('lA', 'label{gml}', '\\mathcal{A}_{a}^{L}=', ',\\ea', v='a1'), r('lAy', 'label{gml}', '\\mathcal{A}_{a}^{L}=', ',\\ea', v='a2')] + \
 both('le', 'following from $L_p^{LG}$ take the form:', '\\ba', ',\\ea', *eom('U}^{L', '^{L}')) + [
 r('ldL', 'L_{Dp}^{LG}(\\tau) =', 'L_{Dp}^{LG}(\\tau) =', ',\\ea'), r('ldc0', "label{Dpbic0'l}", '}', '=0'), r('ldcj', 'label{Dpbicjl}', '}', ' \\Lambda_i^\\mu[b', ('=2', '-2'), v='i1'), r('ldck', 'label{Dpbicjl}', "F^o_{ji} ", '.\\ea', ('=2', '-2'), v='i1'),
 r('lden', '$L_{Dp}^{LG}$ does not depend', 'conserved: \\ba', '= \\frac{4'), r('ldp0', 'label{Dp0l}', '}', '=-'), r('ldP', 'label{Dgml}', 'P^{LG}_M =', '.\\ea', v='M=1'), r('ldP0', 'label{Dgml}', 'P_\\mu^{LG}=', '=constant'), r('ldPi', 'label{Dgml}', '\\La^\\mu_i P_\\mu^{LG}=', '=constants', v='i1'),
 r('ldU', 'label{Dgml}', '\\mathcal{U}^{DL}=', '.\\ea', ('?.', '')), r('ldA', 'label{Dgml}', '\\mathcal{A}_{a}^{DL}=', '.\\ea', v='a1'), r('ldAy', 'label{Dgml}', '\\mathcal{A}_{a}^{DL}=', '.\\ea', v='a2')] + \
 both('lde', 'following from $L_{Dp}^{LG}$ take the form:', '\\ba', ',\\ea', *eom('U}^{DL', '^{DL}')) + [
 # -------------------------------------------- the whole space-time
 r('aL', 'L_p^{A}(\\tau)=', 'L_p^{A}(\\tau)=', '.\\ea'), r('ac0', 'label{c0g}', '}', '=0', ('\\times', '')), r('aci', 'label{cig}', '}', '=0', v='i1'), r('aP', 'P_M = P^{A}_M/V_p', 'P_M =g', ',\\ea', ('_{MN}', 'g_{MN}'), v='M=1'),
 r('aUi', 'label{emg}', '\\mathcal{U}^{in}=-', ' ,', ('(2', '-(2')), r('aAi', 'label{emg}', '\\mathcal{A}_{N}^{in}=', '.\\ea', v='N=1')] + \
 both('aei', 'label{emga}', '}', '.\\ea', ('=\\frac{1}{2}\\p_a \\mathcal{U}^{in}', '-(\\frac{1}{2}\\dU_{a}'), ('2\\p_{[a}\\mathcal{A}_{N]}^{in}\\dot{Y^N}', '(\\dAn_{aN}-\\dAn_{Na})\\dot{Y^N})')) + [
 r('ymu', 'label{ymu}', '\\dot{Y^\\mu}=', '.\\ea', ('P_\\nu', '\\Pm_{\\nu}'), v='mu=3'), r('h', 'metric} appeared', 'h_{ab} =', '.\\ea', v='a1b1'), r('hx', 'metric} appeared', 'h_{ab} =', '.\\ea', v='a1b2'), r('hy', 'metric} appeared', 'h_{ab} =', '.\\ea', v='a2b2'),
 r('aU', 'metric} appeared', '\\mathcal{U}^{A}=', ', \\mathcal', ('P_\\mu', '\\Pm_{\\mu}'), ('P_\\nu', '\\Pm_{\\nu}')), r('aA', 'metric} appeared', '\\mathcal{A}_{a}^{A}=', '.\\ea', ('P_\\nu', '\\Pm_{\\nu}'), v='a1'), r('aAy', 'metric} appeared', '\\mathcal{A}_{a}^{A}=', '.\\ea', ('P_\\nu', '\\Pm_{\\nu}'), v='a2')] + \
 both('ae', 'label{mgemf}', '}', ', \\label', ('= \\frac{1}{2}\\p_a \\mathcal{U}^{A}', '-(\\frac{1}{2}\\dU_{a}'), ('2\\p_{[a}\\mathcal{A}^{A}_{b]}\\dot{Y}^b', '(\\dAe_{ab}-\\dAe_{ba})\\dot{Y}^b)')) + [
 r('adL', 'L_{Dp}^{A}(\\tau) =', 'L_{Dp}^{A}(\\tau) =', ',\\ea'), r('adc0', "label{Dpbic0'g}", '}', '=0'), r('adcj', 'label{Dpbicjg}', '}', ' \\label', ('=2', '-2'), v='i1'), r('adck', 'label{Dpbickg}', '}', '.\\ea', ('=2', '-2'), v='i1'), r('adP', 'label{gmgcd}', 'P^D_\\mu =', '= constants', v='mu=3'),
 r('adPi', 'following compatibility conditions', 'P^D_\\mu =', ',\\ea', v='j1'), r('adUi', 'label{emgd}', '\\mathcal{U}^{Din}=', ', \\mathcal'), r('adAi', 'label{emgd}', '\\mathcal{A}_{N}^{Din}=', '.\\ea', v='N=1')] + \
 both('adei', 'label{emgad}', '}', '.\\ea', ('=\\frac{1}{2}\\p_a \\mathcal{U}^{Din}', '-(\\frac{1}{2}\\dU_{a}'), ('2\\p_{[a}\\mathcal{A}_{N]}^{Din}\\dot{Y^N}', '(\\dAn_{aN}-\\dAn_{Na})\\dot{Y^N})')) + [
 r('ymud', 'label{ymud}', '\\dot{Y^\\mu}=', '.\\ea', ('P^D_\\nu', '\\Pm_{\\nu}'), v='mu=3'), r('adU', 'label{mgecfd}', '\\mathcal{U}^{DA} =', ', \\mathcal', ('P^D_\\mu', '\\Pm_{\\mu}'), ('P^D_\\nu', '\\Pm_{\\nu}'), ('\\times', '')),
 r('adA', 'label{mgecfd}', '\\mathcal{A}_{a}^{DA} =', '.\\ea', ('P^D_\\nu', '\\Pm_{\\nu}'), v='a1'), r('adAy', 'label{mgecfd}', '\\mathcal{A}_{a}^{DA} =', '.\\ea', ('P^D_\\nu', '\\Pm_{\\nu}'), v='a2'),
 r('adk', 'they acquire the form', '\\ba', '.\\ea', ('\\{', '('), ('\\}', ')'), ('P^D_\\rho', '\\Pm_{\\rho}'), ("=-2\\pi", '+2\\pi'), v='j1')] + \
 both('ade', 'label{mgemfd}', '}', ', \\label', ('= \\frac{1}{2}\\p_a \\mathcal{U}^{DA}', '-(\\frac{1}{2}\\dU_{a}'), ('2\\p_{[a}\\mathcal{A}^{DA}_{b]}\\dot{Y}^b', '(\\dAe_{ab}-\\dAe_{ba})\\dot{Y}^b)')) + [
 # -------------------------------------------- the explicit solutions; the sums over the coordinates are formed in probe_branes.erl
 r('t1', 'label{tsol1}', '\\int_{X_0^a}^{X^a} ', 'dx', ('\\mathcal{U}', '\\Us'), ('\\mathcal{G}_{aa}', '\\Gs')), r('xm', 'label{xmus1}', '-\\int_{X^a_0}^{X^a}', 'dx', ('P_\\nu', '\\Pm_{\\nu}'), ('\\mp', '-'), ('\\mathcal{U}^A', '\\Us'), ('h_{aa}', '\\Gs'), v='a1mu3'),
 r('xmd', 'label{xmusd1}', '-\\int_{X^a_0}^{X^a}', 'dx', ('P^D_\\nu', '\\Pm_{\\nu}'), ('\\mp', '-'), ('\\mathcal{U}^{DA}', '\\Us'), ('h_{aa}', '\\Gs'), v='a1mu3'),
 r('eedA', 'label{eed}', '}', ' + \\dot', ('\\frac{d}{d\\tau}(\\mathcal{G}_{aa}\\dot{Y}^a )^2', '\\dT'), ('\\dot{Y}^a', '\\ya '), ('\\p_a(\\mathcal{G}_{aa}\\mathcal{U} )', '\\dGU')),
 r('eedB', 'label{eed}', '\\dot{Y}^a\\sum_{b\\ne a} ', ' = 0', ('\\p_a(\\frac{\\mathcal{G}_{aa}}{\\mathcal{G}_{bb}} )', '\\dR '), ('(\\mathcal{G}_{bb}\\dot{Y}^b )', '(\\Gt \\yb)'), ('4\\p_{[a}\\mathcal{A}_{b]}', '2\\Ff '), ('\\mathcal{G}_{aa}', '\\Gs '), ('\\dot{Y}^b', '\\yb ')),
 r('fia', 'label{fia}', '=D_{\\alpha} (Y^{a\\ne\\alpha} )', '= E', ('\\mathcal{G}_{\\alpha\\alpha}', '\\Gt '), ('\\mathcal{U}', '\\Us'), ('(\\mathcal{A}_r-\\p_r f )', '\\Ar '), ('\\dot{Y}^r', '\\yr ')),
 r('fir', 'label{fir}', '= ', ' -\\sum', ('\\mathcal{G}_{rr}', '\\Gs '), ('[', '('), ('\\mathcal{U}', '\\Us'), ('n_\\alpha', '\\na '), ('(\\mathcal{A}_r-\\p_r f )', '\\Ar '), ('\\dot{Y}^r', '\\yr -\\sD)')),
]
P = [ # ------------------------------------------------ hep-th/0206253
 r('La1', 'we will use the action', '\\xi \\{', '\\},', ('(\\p_0-\\lambda^i\\p_i ) X^M(\\p_0-\\lambda^j\\p_j )X^N', '\\Dx_{M}\\Dx_{N}'), ('[g_{MN}(X )\\p_iX^M\\p_jX^N ]', '(\\Gw_{ij})'), ('B_{M_0\\ldots M_p}(X)\\p_0X^{M_0}\\ldots\\p_pX^{M_p}', '\\Wz')),
 r('c0', 'one obtains the constraints', '\\ba', '=0', ('(\\p_0-\\lambda^i\\p_i )X^M (\\p_0-\\lambda^j\\p_j )X^N', '\\Dx_{M}\\Dx_{N}'), ('[g_{MN}\\p_iX^M\\p_jX^N ]', '(\\Gw_{ij})')), r('cj', 'one obtains the constraints', '=0, ', '=0', ('(\\p_0-\\lambda^i\\p_i )X^M \\p_jX^N', '\\Dx_{M}\\Xm_{Nj}'), v='j1'),
 r('pbem', 'equations of motion take the form:', '\\ba', ',\\ea', ('(\\p_0-\\lambda^i\\p_i ) (\\p_0-\\lambda^j\\p_j )X^N', '\\Dq_{N}'), ('\\p_i(\\ul{G}G^{ij}\\p_j X^N )', '\\Pb_{N}'), ('(\\p_0-\\lambda^i\\p_i )X^M (\\p_0-\\lambda^j\\p_j )X^N', '\\Dx_{M}\\Dx_{N}'), ('\\ul{G}G^{ij}\\p_i X^M\\p_j X^N', '\\Gb \\Gj_{ij}\\Xm_{Mi}\\Xm_{Nj}'),
   ('=2\\lambda^0T_p H_{LM_0\\ldots M_p}\\p_0X^{M_0}\\ldots\\p_pX^{M_p}', '-2\\lambda^0T_p\\Hl_{L}'), ('\\Gamma_{L,MN}', '\\Gl_{LMN}'), v='L=1'),
 r('sL', 'subsection{Static Gauge}', 'L^{SG}=', '.\\ea', st=True), r('sc0', 'Now, the constraints are:', '\\ba', '=0', st=True), r('sci', 'Now, the constraints are:', '=0, ', '=0', st=True, v='U3'), r('sen', 'the energy $E$ is conserved:', '\\ba', '= \\frac{4', st=True), r('sp0', 'replace this equality by the following one', '\\ba', '=-', st=True),
 r('sU', 'dot{X^b} +V^{SG}=0', 'V^{SG} =', ' \\mathcal{A}', st=True), r('sA', 'can be reduced to the equalities', '\\mathcal{A}_{a}^{SG} =', '.\\ea', st=True, v='a1'), r('sAy', 'can be reduced to the equalities', '\\mathcal{A}_{a}^{SG} =', '.\\ea', st=True, v='a2')] + \
 both('se', 'can be reduced to the equalities', '\\ba', ', g_{ab}', ('\\p_a V^{SG} = 2\\p_{[a}\\mathcal{A}_{b]}^{SG}\\dot{X^b}', '\\dU_{a}-(\\dAe_{ab}-\\dAe_{ba})\\dot{X^b}'), st=True) + [
 r('t1', 'we can always integrate', '\\int_{X_0^a}^{X^a} ', 'd u', ('V^{SG}', '\\Us'), ('g_{aa}', '\\Gs')), r('eedA', 'supposing the metric $g_{ab}$ is a diagonal one', '\\ba', ' + \\dot{X}^a\\sum', ('\\frac{d}{d\\tau}(g_{aa}\\dot{X}^a )^2', '\\dT'), ('\\dot{X}^a', '\\ya '), ('\\p_a(g_{aa} V^{SG} )', '\\dGU')),
 r('eedB', 'supposing the metric $g_{ab}$ is a diagonal one', '\\dot{X}^a\\sum_{b\\ne a} ', ' = 0', ('\\p_a(\\frac{g_{aa}}{g_{bb}} )', '\\dR '), ('(g_{bb}\\dot{X}^b )', '(\\Gt \\yb)'), ('4\\p_{[a}\\mathcal{A}_{b]}^{SG}', '2\\Ff '), ('g_{aa}', '\\Gs '), ('\\dot{X}^b', '\\yb ')),
 r('fia', 'The result of integrations is the following', '= D_{\\alpha} (X^{a\\ne\\alpha} )', ' = E', ('g_{\\alpha\\alpha}', '\\Gt '), ('V^{SG}', '\\Us'), ('( \\mathcal{A}_{r}^{SG}-\\p_r f )', '\\Ar '), ('\\dot{X}^r', '\\yr ')),
 r('fir', 'The result of integrations is the following', '(g_{rr}\\dot{Z}^{r} )^2 = ', ' = E', ('g_{rr}\\{', '\\Gs('), ('n_{\\alpha}', '\\na '), ('V^{SG}', '\\Us'), ('\\sum_{\\alpha}\\frac{D_{\\alpha}}{g_{\\alpha\\alpha}} \\}', '\\sD)'), ('(\\mathcal{A}_{r}^{SG}-\\p_r f )', '\\Ar ')), r('zr', 'The result of integrations is the following', '\\dot{Z}^r = ', ',\\ea', ('\\dot{X}^r', '\\yr '), ('n_{\\alpha}', '\\na '), ('g_{rr}', '\\Gs '), ('(\\mathcal{A}_{r}^{SG}-\\p_r f )', '\\Ar ')),
 r('lL', 'one obtains the Lagrangian', 'L^{R}=', ',\\h', rot=True), r('lc0', 'the constraints \\ba g_{ab}\\dot{X^a}\\dot{X^b} + 2(\\Lambda', '\\ba', '=0', ('\\times', ''), rot=True), r('lci', 'the constraints \\ba g_{ab}\\dot{X^a}\\dot{X^b} + 2(\\Lambda', '=0, ', '=0', rot=True, v='i1'),
 r('lp0', 'the conserved energy', '\\ba', '=-', rot=True), r('lU', 'replaced with $V^{R}$', 'V^{R} =', ', \\mathcal', ('\\times', ''), rot=True), r('lA', 'replaced with $V^{R}$', '\\mathcal{A}_{a}^{R} =', '.\\ea', rot=True, v='a1'), r('lAy', 'replaced with $V^{R}$', '\\mathcal{A}_{a}^{R} =', '.\\ea', rot=True, v='a2')] + \
 both('le', 'the equations of motion and the effective constraint \\ba g_{ab}', '\\ba', ', g_{ab}', ('\\p_a V^{R} = 2\\p_{[a}\\mathcal{A}_{b]}^{R}\\dot{X^b}', '\\dU_{a}-(\\dAe_{ab}-\\dAe_{ba})\\dot{X^b}'), rot=True) + [
 r('LD', 'classically equivalent action', '\\int d^{p+1}\\xi \\frac', ', \\mathcal{F}_{mn}', ('{e^{-a\\Phi}}{4\\lambda^0}', '\\frac{e^{-a\\Phi}}{4\\lambda^0}'), ('\\det(G_{ij})', '\\Gb'), ('G_{00}', '\\Gw_{00}'), ('G_{0i}', '\\Gw_{0i}'), ('G_{ij}', '\\Gw_{ij}'), ('\\mathcal{F}', '\\Bw'), ('C_{M_0\\ldots M_p}\\p_0X^{M_0}\\ldots\\p_pX^{M_p}', '\\Wz')),
 r('sdL', 'the reduced Lagrangian is given by', 'L_D^{SG} =', '.\\ea', st=True), r('sdU', 'where now', 'V_D^{SG} =', ', \\mathcal', st=True), r('sdA', 'where now', '\\mathcal{A}_{a}^{DS} =', '.\\ea', st=True, v='a1'), r('sdAy', 'where now', '\\mathcal{A}_{a}^{DS} =', '.\\ea', st=True, v='a2')] + \
 both('sde', 'which have the previous form', '\\ba', ', g_{ab}', ('\\p_a V_D^{SG} = 2\\p_{[a}\\mathcal{A}_{b]}^{DS}\\dot{X^b}', '\\dU_{a}-(\\dAe_{ab}-\\dAe_{ba})\\dot{X^b}'), st=True) + [
 r('ldU', 'we have to use the potential', 'V_D^{R} =', ', C_m', rot=True),
 r('m1', 'the following $p$-brane metric', 'G_{00}=', ', G', st=True), r('m1j', 'the following $p$-brane metric', 'G_{0j}=', ',\\h', st=True, v='W3'), r('m2', 'corresponding generalization for the D$p$-brane metric', 'G_{00} =', ', G_{0j}', st=True), r('m2j', 'corresponding generalization for the D$p$-brane metric', 'G_{0j} =', ',\\h', st=True, v='W3'),
 r('m3', 'In rotated gauge, the induced', 'G_{00}=', ', G', rot=True), r('m3j', 'In rotated gauge, the induced', 'G_{0j}=', ',\\h', rot=True, v='j1'), r('m4', 'metric induced on the D$p$-brane is the following', 'G_{00} =', ', G_{0j}', rot=True), r('m4j', 'metric induced on the D$p$-brane is the following', 'G_{0j} =', ', G_{ij}', rot=True, v='j1'),
]
RULES = {'hep-th/0211181': Q, 'hep-th/0206253': P}
