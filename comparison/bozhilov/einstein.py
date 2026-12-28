"""Index notation: norm() writes the tensors of the LaTeX as variables with the indices below, \\Lambda^\\mu_i -> \\La_{\\mu i}, and expand() sums the
repeated indices of a parsed formula over the ranges R. An index that occurs once is free; its value is given, 'a1b2' for a = 1, b = 2."""
import re
R = {**dict.fromkeys(('mu', 'nu', 'rho', 'lambda'), '034'), **dict.fromkeys('abc', '12'), **dict.fromkeys('ij', '12'), **dict.fromkeys('MNLKS', '03412'), **dict.fromkeys('mn', '01'), **dict.fromkeys('PQ', '012'), **dict.fromkeys('ABC', '123'), **dict.fromkeys('UW', '34'), 'alpha': '0123456789abcdef', 'beta': '0123456789abcdefghijklmnopqrstuv'}
IDX = re.compile(r'alpha|beta|mu|nu|rho|lambda|[abcijmnMNLKSPQABCUW]|\d')
TENSORS = {'La', 'la', 'g', 'gi', 'h', 'Zp', 'Zq', 'Yd', 'Yq', 'b', 'Pc', 'Pd', 'K', 'dK', 'Ae', 'dAe', 'dU', 'dh', 'dg', 'G', 'Cp', 'Am', 'Gl', 'Gu', 'Dx', 'Dq', 'Xs', 'Xq', 'Pa', 'Pb', 'Kk', 'gam', 'eps', 'Gh', 'Hh', 'Pm', 'Xm', 'Dd', 'Cv',
           'gI', 'gB', 'Bg', 'Ll', 'Mm', 'Mi', 'Aj', 'AB', 'Dl', 'GM', 'GD', 'HA', 'Fp', 'Fm', 'Fq', 'Fr', 'Dt', 'Az', 'Ak', 'Bk', 'Kj', 'Sj', 'Rj', 'Kl', 'Sl', 'Rl', 'dKj', 'dSj', 'dRj', 'Mj', 'Nj', 'Ml', 'Nl',
           'Vd', 'dI', 'Ph', 'dPz', 'dP', 'eh', 'dez', 'dE', 'Fz', 'Fe', 'Sv',
           'Tj', 'Th', 'eA', 'dA', 'PA', 'dPA', 'se', 'Xs', 'pau', 'Io', 'Ip', 'Im', 'eo', 'ep', 'em', 'Po', 'Pp', 'Pq', 'jo', 'VYY', 'Vq', 'dVq',
           'bt', 'Bp', 'Dm', 'Hl', 'Fo', 'ka', 'Gw', 'Gj', 'Gi', 'Bw', 'dAn'}
X = r'(\\mu|\\nu|\\rho|\\lambda|\w)'
def norm(t):
    t = re.sub(r'([_^])\{%s\}' % X, r'\1\2 ', t)
    t = re.sub(r'\\La(?![a-zA-Z])', r'\\Lambda', t); t = re.sub(r'\\la(?![a-zA-Z])', r'\\lambda', t); t = re.sub(r'\\s(?![a-zA-Z])', r'\\sigma ', t)
    t = re.sub(r'\\Lambda_%s\s*\^\s*%s' % (r'(\w)', X), r' \\La_{\2 \1}', t); t = re.sub(r'\\Lambda\^%s\s*_%s' % (X, r'(\w)'), r' \\La_{\1 \2}', t)
    t = re.sub(r'\\left\(g\^\{-1\}\\right\)\^|\(g\^\{-1\}\)\^', r'\\gi_', t)
    t = re.sub(r"Z''\^%s" % X, r' \\Zq_{\1}', t); t = re.sub(r"Z'\^%s" % X, r' \\Zp_{\1}', t)
    t = re.sub(r'\\ddot\{Y\^%s\}|\\ddot\{Y\}\^%s' % (X, X), lambda m: r' \Yq_{%s}' % (m[1] or m[2]), t); t = re.sub(r'\\dot\{Y\^%s\}|\\dot\{Y\}\^%s' % (X, X), lambda m: r' \Yd_{%s}' % (m[1] or m[2]), t)
    t = re.sub(r'\\lambda\^0', r' \\lz ', t); t = re.sub(r'\\lambda\^%s' % r'(i|j|1|2)', r' \\la_{\1}', t)
    t = re.sub(r'\\Delta\^2_\{(\d\d)\}', r' \\Delta_{\1}^2', t); t = re.sub(r'\\mathcal\{P\}\^2_', r' \\Pc_', t)
    t = re.sub(r'B_\{%s\s*12\}' % X, r'(b_{\1\\rho\\lambda}\\La_{\\rho 1}\\La_{\\lambda 2})', t); return t
def ind(v):
    b, _, i = v.partition('_'); return (b, IDX.findall(i)) if b in TENSORS and i else (v, None)
def idx(t):
    k = t[0]
    if k == 'v': i = ind(t[1])[1] or []; return {x for x in i if x in R and i.count(x) == 1}
    if k == '*': return idx(t[1]) ^ idx(t[2])
    if k == '/': return idx(t[1])
    if k in '+-' : return idx(t[2]) | idx(t[1])
    return set()
def add(L):
    a = L[0]
    for b in L[1:]: a = ('+', a, b)
    return a
def expand(t, val):
    k = t[0]
    if k == 'n': return t
    if k == 'v': b, i = ind(t[1]); return ('v', b + '_' + ''.join(val.get(x, x) for x in i)) if i else t
    if k == 'f' and t[1] == 'det':
        p, q = sorted(idx(t[2][0]) - set(val)); e = lambda x, y: expand(t[2][0], {**val, p: x, q: y}); u, w = R[p]; return ('-', ('*', e(u, u), e(w, w)), ('*', e(u, w), e(w, u)))
    if k == 'f': return (k, t[1], [expand(x, val) for x in t[2]])
    if k == '*':
        c = sorted(idx(t[1]) & idx(t[2])); L = [val]
        for x in c: L = [{**v, x: y} for v in L for y in R[x]]
        return add([(k, expand(t[1], v), expand(t[2], v)) for v in L])
    return (k, expand(t[1], val), expand(t[2], val))
def free(s): return dict(re.findall(r'(alpha|beta|mu|nu|[abcijMNLKSPQABCUW])=?(\d)', s))
