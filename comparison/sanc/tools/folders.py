"""The folders of docs/reports/sanc: README.md and copies of the stored output in each, and the index docs/reports/sanc/README.md, from the reports'
sources, the programs and the table in docs/reports/README.md:  python3 comparison/sanc/tools/folders.py [check]
With check nothing is written; the exit code is 1 if a file is missing or out of date."""
import pathlib, re, sys
ROOT = pathlib.Path(__file__).resolve().parents[3]; S = ROOT / 'docs/reports/sanc'; CERT = 'examples/lean/certificates/'; CHECK = sys.argv[1:] == ['check']
REFS = {k: t for k, t in re.findall(r'(?m)^\{"([^"]+)",\s*\{"((?:[^"\\]|\\.)*)"', (ROOT / 'docs/reports/refs.config').read_text())}
FOUND = {i: res.strip() for i, _, res in re.findall(r'(?m)^\| \[[^\]]*\]\(sanc/(arXiv_[^/)]+)/[^)]*\)[^|]*\| ([^|]*)\| (.*) \|$', (ROOT / 'docs/reports/README.md').read_text())}
stale = []

def put(path, data):
    if path.exists() and path.read_bytes() == data: return
    if CHECK: stale.append(str(path.relative_to(ROOT)))
    else: path.write_bytes(data)

def link(path, base, text=None): return f'[{text or path.split("/")[-1]}]({"../" * len(base.relative_to(ROOT).parts)}{path})'
def code(src): return [b.split('\n') for b in re.findall(r'(?m)^@code\n((?:.+\n)+)', src + '\n')]
def order(pid): d = re.sub(r'\D', '', pid.split('/')[-1]); return (int(d[:4]) if int(d[:4]) < 9000 else int(d[:4]) - 10000, d)

def programs(src):
    """the scripts that the report names and the files with published values that they load"""
    named = [p.rstrip('.') for p in re.findall(r'comparison/[\w./-]+', src)]; out = []
    for p in dict.fromkeys(named):
        if re.search(r'\.(escript|config|erl)$', p) and (ROOT / p).is_file(): out.append(p)
        if p.endswith('.escript') and (ROOT / p).is_file():
            d = p.rsplit('/', 1)[0]; words = set(re.findall(r'"([a-z_0-9]+)"', (ROOT / p).read_text()))
            out += [f'{d}/{w}.erl' for w in sorted(words) if w.endswith('_published') and (ROOT / d / (w + '.erl')).is_file()]
    return list(dict.fromkeys(out))

def results(src):
    out = [p for p in dict.fromkeys(q.rstrip('.') for q in re.findall(r'comparison/[\w./-]+', src)) if '/results/' in p and (ROOT / p).is_file()]
    return out + [f'docs/reports/sanc/data/{k}_{n}.txt' for k, n in dict.fromkeys(re.findall(r'(?m)^@(hard|qed) (\w+)', src))]

rows = []
for d in sorted(p for p in S.iterdir() if p.is_dir() and p.name.startswith('arXiv_')):
    n = d.name; src = (d / (n + '.src')).read_text(); pid = re.search(r'(?m)^source: (.*)$', src)[1]; cite = REFS[pid]; what, found = re.search(r'(?m)^compared: (.*)$', src)[1], FOUND[n]
    lean = [x for x in dict.fromkeys(re.findall(r'\b\w+\.lean\b', src)) if (ROOT / CERT / x).exists()]; progs, res = programs(src), results(src); assert lean and progs, n
    t = [f'# arXiv:{pid}', '', f'{cite} [arXiv:{pid}](https://arxiv.org/abs/{pid})', '', f'Compared: {what}.', '', '| file | content |', '| --- | --- |',
         f'| [{n}.pdf]({n}.pdf) | the report; also as [Markdown]({n}.md) and [LaTeX]({n}.tex), built from [the source]({n}.src) |']
    for p in res:
        f = p.split('/')[-1]; put(d / f, (ROOT / p).read_bytes()); t.append(f'| [{f}]({f}) | the output of the program; a copy of {link(p, d, p)} |')
    pages = [p for p in dict.fromkeys(q.rstrip('.') for q in re.findall(r'comparison/\w+/README\.md', src))]
    if not res and not pages: pages = [f'{progs[0].rsplit("/", 1)[0]}/README.md']
    t += [f'| {link(p, d, p.split("/", 1)[1])} | the comparison in detail, with the numbers |' for p in pages]
    t += [f'| {link(p, d)} | {"the published values" if "published" in p or p.endswith(".config") else "the program"} |' for p in progs]
    t += [f'| {link(CERT + x, d)} | Lean 4 certificate |' for x in lean]
    blocks = code(src); setup = [l for b in blocks for l in b if re.match(r'(curl|tar|wget) ', l)]; run = [l for b in blocks if any('escript comparison/' in l for l in b) for l in b if l]
    commit = re.search(r'(?m)^git checkout (\w+)', src)[1]
    t += ['', f'Run it, in the main folder of PQCF; the report was made at commit {commit}:', '', '```sh', 'rebar3 compile', *dict.fromkeys(setup), *dict.fromkeys(run), f'LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh {" ".join(lean)}', '```', '',
          f'Result: {found}.', '', 'The report has the details, in the section "How to reproduce the results".', '']
    put(d / 'README.md', '\n'.join(t).encode())
    show = lambda ps: ', '.join(ps)
    rows.append((order(pid), f'| [{pid}](https://arxiv.org/abs/{pid}) | {cite} | [folder]({n}) | [report]({n}/{n}.pdf) | ' + (show([f'[{p.split("/")[-1]}]({n}/{p.split("/")[-1]})' for p in res]) or show([link(p, S, p.split('/', 1)[1]) for p in pages])) + ' | '
                 + show([link(p, S) for p in progs if p.endswith('.escript')]) + ' | ' + show([link(CERT + x, S) for x in lean]) + ' |'))
put(S / 'README.md', '\n'.join(['# The papers of the SANC group and papers compared with SANC', '',
    'One folder for each paper, from the oldest to the newest. It has the report, the stored output, and a README with links to the program, the published values and the Lean 4 certificates, and with the commands.',
    'The programs serve several papers and are in [comparison](../../../comparison); the certificates are in [examples/lean/certificates](../../../examples/lean/certificates).',
    'What was found in each paper is in the table of [docs/reports](../README.md#sanc).', '', '| arXiv | paper | folder | report | results | program | certificates |', '| --- | --- | --- | --- | --- | --- | --- |', *[r[1] for r in sorted(rows)], '']).encode())
print(len(rows), 'folders', *(['out of date:', *stale] if stale else [])); sys.exit(1 if stale else 0)
