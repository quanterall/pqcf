"""The printed formulas of the papers as pq_mpk trees: formulas/ID.config, a list of {Name, LaTeX, Tree}, cut out of the
papers' LaTeX by the rules in rules/*.py and parsed by texpr.py. Needed only to regenerate the files.

    python3 extract.py DIR [ID ...]      DIR/ID.txt: the LaTeX of the paper without preamble and bibliography, its macros for \\nn and \\h kept
"""
import importlib.util, pathlib, re, sys
from texpr import parse, clean
HERE = pathlib.Path(__file__).resolve().parent

def erl(a):
    k = a[0]
    if k == 'n': return str(int(a[1]))
    if k == 'v' and a[1] == 'pi': return 'pi'
    if k == 'v': return '{v,"%s"}' % a[1]
    if k == 'f' and a[1] == 'arcsinh': x = a[2][0]; return erl(('f', 'log', [('+', x, ('f', 'sqrt', [('+', ('*', x, x), ('n', '1'))]))]))
    if k == 'f' and a[1] == 'arctanh': x = a[2][0]; return erl(('/', ('f', 'log', [('/', ('+', ('n', '1'), x), ('-', ('n', '1'), x))]), ('n', '2')))
    if k == 'f' and a[1] == 'cosh': x = a[2][0]; return erl(('/', ('+', ('f', 'exp', [x]), ('f', 'exp', [('-', ('n', '0'), x)])), ('n', '2')))
    if k == 'f' and a[1] == 'tanh': x = ('f', 'exp', [('*', ('n', '2'), a[2][0])]); return erl(('/', ('-', x, ('n', '1')), ('+', x, ('n', '1'))))
    if k == 'f': return "{f,'%s',[%s]}" % ({'ellK': 'K', 'ellE': 'E', 'appellf1': 'appell'}.get(a[1], a[1]), ','.join(erl(b) for b in a[2]))
    return "{'%s',%s,%s}" % (k, erl(a[1]), erl(a[2]))

def cut(t, after, start, end):
    i = t.index(after); i = t.index(start, i) + len(start); return t[i:t.index(end, i)]

def main(d, ids):
    for f in sorted((HERE / 'rules').glob('*.py')):
        spec = importlib.util.spec_from_file_location(f.stem, f); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
        for pid, rules in m.RULES.items():
            if ids and pid not in ids: continue
            t = open(f'{d}/{pid.replace("/", "_")}.txt', encoding='utf8').read(); out = []
            for name, after, start, end, *rep in rules:
                try:
                    s = cut(t, after, start, end)
                    for a, b in (rep[0] if rep else []):
                        if a[0] == '~': s = re.sub(r'\s*'.join(re.escape(c) for c in a[1:] if not c.isspace()), lambda _: b, s); continue   # optional, any spacing
                        if a[0] == '?': a = a[1:]                   # optional
                        elif a not in s: raise ValueError(f'not found: {a}')
                        s = s.replace(a, b)
                    tree = erl(parse(s))
                except Exception as e: print('FAILED', pid, name, repr(e)[:300]); continue
                out.append('{"%s",\n <<"%s"/utf8>>,\n %s}.\n' % (name, re.sub(r'\s+', ' ', s).strip().replace('\\', '\\\\').replace('"', '\\"'), tree))
            (HERE / 'formulas').mkdir(exist_ok=True)
            (HERE / 'formulas' / (pid.replace('/', '_') + '.config')).write_text('%% -*- coding: utf-8 -*- made by extract.py from the LaTeX of arXiv:' + pid + '\n' + ''.join(out), encoding='utf8')
            print(pid, len(out), 'formulas')
main(sys.argv[1], sys.argv[2:])
