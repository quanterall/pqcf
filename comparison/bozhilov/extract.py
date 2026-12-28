"""The printed formulas of the papers as pq_mpk trees: docs/reports/strings/arXiv_ID_*/formulas.config, a list of {Name, LaTeX, Tree}, cut out of the
papers' LaTeX by the rules in rules/*.py and parsed by texpr.py. Needed only to regenerate the files.

    python3 extract.py DIR [ID ...]      DIR/ID.txt: the LaTeX of the paper without preamble and bibliography, its macros for \\nn and \\h kept
"""
import importlib.util, pathlib, re, sys
from texpr import parse, clean
import einstein
HERE = pathlib.Path(__file__).resolve().parent
PAPERS = HERE.parents[1] / 'docs' / 'reports' / 'strings'

def erl(a):
    k = a[0]
    if k == 'n': return str(int(a[1]))
    if k == 'v' and a[1] == 'pi': return 'pi'
    if k == 'v': return '{v,"%s"}' % a[1]
    if k == 'f' and a[1] == 'arcsinh': x = a[2][0]; return erl(('f', 'log', [('+', x, ('f', 'sqrt', [('+', ('*', x, x), ('n', '1'))]))]))
    if k == 'f' and a[1] == 'arctanh': x = a[2][0]; return erl(('/', ('f', 'log', [('/', ('+', ('n', '1'), x), ('-', ('n', '1'), x))]), ('n', '2')))
    if k == 'f' and a[1] == 'cosh': x = a[2][0]; return erl(('/', ('+', ('f', 'exp', [x]), ('f', 'exp', [('-', ('n', '0'), x)])), ('n', '2')))
    if k == 'f' and a[1] == 'sinh': x = a[2][0]; return erl(('/', ('-', ('f', 'exp', [x]), ('f', 'exp', [('-', ('n', '0'), x)])), ('n', '2')))
    if k == 'f' and a[1] == 'tanh': x = ('f', 'exp', [('*', ('n', '2'), a[2][0])]); return erl(('/', ('-', x, ('n', '1')), ('+', x, ('n', '1'))))
    if k == 'f': return "{f,'%s',[%s]}" % ({'ellK': 'K', 'ellE': 'E', 'appellf1': 'appell'}.get(a[1], a[1]), ','.join(erl(b) for b in a[2]))
    return "{'%s',%s,%s}" % (k, erl(a[1]), erl(a[2]))

def cut(t, after, start, end):
    i = t.index(after); i = t.index(start, i) + len(start); return t[i:t.index(end, i)]

def sums(t):
    """\\sum_{a=1}^{4} X_a, \\sum_{a<b=1}^{4} X_ab written out; X goes to the next + or - outside brackets"""
    t = clean(t)
    while True:
        m = None
        for m in re.finditer(r'\\sum(?:\\limits)?_\{(a|i|r|s|k|n|a<b|k<n)=(\d)\}\^\{(\d)\}', t): pass           # the last one first: it has no sum inside
        if not m: return t
        i, dep = m.end(), 0
        while i < len(t):
            c = t[i]
            if c in '([{': dep += 1
            elif c in ')]}':
                if dep == 0: break
                dep -= 1
            elif c in '+-=,' and dep == 0 and t[m.end():i].strip(): break
            i += 1
        while t[i - 1] == '\\': i -= 1                                                              # \} belongs to the outside
        x, lo, hi = t[m.end():i], int(m[2]), int(m[3]); sub = lambda x, k, n: re.sub(r'_(?:%s(?![a-zA-Z])|\{%s\})' % (k, k), '_%d' % n, re.sub(r'_\{%s(\d)\}' % k, r'_{%d\1}' % n, x))
        L = [sub(sub(x, m[1][0], p), m[1][2], q) for p in range(lo, hi + 1) for q in range(p + 1, hi + 1)] if '<' in m[1] else [sub(x, m[1], p) for p in range(lo, hi + 1)]
        t = t[:m.start()] + '(' + '+'.join('(' + y + ')' for y in L) + ')' + t[i:]

def over(t):
    """{a \\over b} of plain TeX to \\frac{a}{b}, the innermost first"""
    while True:
        m = re.search(r'\\over(?![a-zA-Z])', t)
        if not m: return t
        i, dep = m.start(), 0
        while dep or t[i - 1] != '{' or t[i - 2:i - 1] == '\\': i -= 1; dep += {'}': 1, '{': -1}.get(t[i], 0)
        j, dep = m.end(), 0
        while dep or t[j] != '}': dep += {'{': 1, '}': -1}.get(t[j], 0); j += 1
        t = t[:i - 1] + '\\frac{' + t[i:m.start()] + '}{' + t[m.end():j] + '}' + t[j + 1:]

def part(m, t, name):
    """PARTS of a rules file: prefix of the name -> the part of the paper (and a function to apply to it)"""
    u = t
    for k, (i, j, *g) in getattr(m, 'PARTS', {}).items():
        if name.startswith(k): u = t[t.index(i):t.index(j, t.index(i) + 1)]; u = g[0](u) if g else u
    return u

def text(m, d, pid):
    t = open(f'{d}/{pid.replace("/", "_")}.txt', encoding='utf8').read()
    return re.sub(r'\s+', ' ', getattr(m, 'PRE', str)(t)) if getattr(m, 'FLAT', False) else t              # the rules of this file are written with single spaces

def read(s, rep):
    """the changes of a rule, then the tree"""
    val = None
    for a, b in rep:
        if a == '#sums': s = sums(s); continue
        if a == '#over': s = over(s); continue
        if a == '#fn': s = b(s); continue                                             # a function of the rules file
        if a == '#idx': val = einstein.free(b); continue                              # as #ein, for names that are written already
        if a == '#ein': s = einstein.norm(s); val = einstein.free(b); continue       # tensors, with the values of the free indices
        if a[0] == '~': s = re.sub(r'\s*'.join(re.escape(c) for c in a[1:] if not c.isspace()), lambda _: b, s); continue   # optional, any spacing
        if a[0] == '?': a = a[1:]                   # optional
        elif a not in s: raise ValueError(f'not found: {a}')
        s = s.replace(a, b)
    return s, erl(parse(s) if val is None else einstein.expand(parse(s), val))

def entry(name, s, tree): return '{"%s",\n <<"%s"/utf8>>,\n %s}.\n' % (name, re.sub(r'\s+', ' ', s).strip().replace('\\', '\\\\').replace('"', '\\"'), tree)

def bare(t):
    """LaTeX without spacing, labels, line breaks, braces and sizes, to find a formula of one text in another"""
    t = re.sub(r'\\(left|right)\s*\.|\\mathbf(?![a-zA-Z])|\\mathrm(?![a-zA-Z])|\\label\{[^}]*\}', '', re.sub(r'(?<!\\)%.*', '', t))
    t = re.sub(r'\\([hv]space\{[^}]*\}|(nn|nl|nonumber|h|q?quad|left|right|big|Big|bigg|Bigg|Bigl|Bigr|bigl|bigr|Biggl|Biggr|biggl|biggr|displaystyle|scriptsize|bf|em|it|mbox|text|textrm|cal)(?![a-zA-Z]))', '', t)
    t = re.sub(r'\\(begin|end)\{[a-z*]*\}|\\(bea|eea|be|ee|ba|ea)(?![a-zA-Z])', '', t).replace('\\\\', '')
    for a, b in (('la', 'lambda'), ('La', 'Lambda'), ('p', 'partial')): t = re.sub(r'\\%s(?![a-zA-Z])' % a, lambda _: '\\' + b, t)
    t = t.replace('\\vert', '|').replace('\\mid', '|')
    return re.sub(r'_?2F_1', 'F', re.sub(r'[\s&{}~]|\\(?![a-zA-Z|])|\\[,;!]', '', t))                                 # with or without the indices of 2F1

def main(d, ids):
    mods = {}
    for f in sorted((HERE / 'rules').glob('*.py')):
        spec = importlib.util.spec_from_file_location(f.stem, f); mods[f.stem] = m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
    for m in mods.values():
        for pid, rules in m.RULES.items():
            if ids and pid not in ids: continue
            t = text(m, d, pid); out = []
            for name, after, start, end, *rep in rules:
                try: s, tree = read(cut(part(m, t, name), after, start, end), rep[0] if rep else [])
                except Exception as e: print('FAILED', pid, name, repr(e)[:300]); continue
                out.append(entry(name, s, tree))
            own = {r[0] for r in rules}; T = bare(t)
            for q in getattr(m, 'REPEATS', {}).get(pid, []):                                              # papers whose formulas this one repeats: those with the same LaTeX, up to spacing
                k = next(k for k in mods.values() if q in k.RULES); u = text(k, d, q); n = len(out)
                for name, after, start, end, *rep in k.RULES[q]:
                    s = cut(part(k, u, name), after, start, end)
                    b = bare(s); c = b
                    for x, y in getattr(m, 'NOTATION', {}).get(q, []): c = re.sub(x, lambda _: y, c)                # the same formula in the notation of the repeating text
                    if f'{q} {name}' not in own and f'{q} {name}' not in getattr(m, 'SKIP', ()) and len(b) >= 10 and (b in T or c in T): out.append(entry(f'{q} {name}', *read(s, rep[0] if rep else [])))
                print(pid, 'repeats', len(out) - n, 'of', len(k.RULES[q]), 'formulas of', q)
            [folder] = PAPERS.glob('arXiv_' + pid.replace('/', '_') + '_*/')                                    # a new paper needs its folder first
            (folder / 'formulas.config').write_text('%% -*- coding: utf-8 -*- made by extract.py from the LaTeX of arXiv:' + pid + '\n' + ''.join(out), encoding='utf8')
            print(pid, len(out), 'formulas')
if __name__ == '__main__': main(sys.argv[1], sys.argv[2:])
