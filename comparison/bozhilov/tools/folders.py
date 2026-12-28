"""README.md of every folder in docs/reports/strings, and the index docs/reports/strings/README.md, from the reports' sources, the programs
and the results:  python3 comparison/bozhilov/tools/folders.py"""
import importlib.util, pathlib, re, sys
sys.dont_write_bytecode = True
ROOT = pathlib.Path(__file__).resolve().parents[3]; B = ROOT / 'comparison/bozhilov'; S = ROOT / 'docs/reports/strings'
PROG = {i: f.name for f in sorted(B.glob('*.erl')) for m in re.findall(r'(?m)^ids\(\) ->\s*\[([^\]]*)\]', f.read_text()) for i in re.findall(r'"([^"]+)"', m)}
sys.path.insert(0, str(B)); RULES = {}
for f in sorted((B / 'rules').glob('*.py')):
    spec = importlib.util.spec_from_file_location(f.stem, f); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); RULES |= {i: f.name for i in m.RULES}
TITLE = {k: t for k, t in re.findall(r'\{"([^"]+)",\s*\{"((?:[^"\\]|\\.)*)"', (ROOT / 'docs/reports/refs.config').read_text())}

def link(text, path, base): return f'[{text}]({"../" * len(base.relative_to(ROOT).parts)}{path})'
def year(i): n = int(re.sub(r'\D', '', i)[:4]); return (n if n < 9000 else n - 10000)                                  # 9711 before 0011

rows = []
for d in sorted(p for p in S.iterdir() if p.is_dir()):
    src = (d / (d.name + '.src')).read_text(); meta = dict(l.split(': ', 1) for l in src.split('\n\n')[0].split('\n')); pid = re.match(r'arXiv_((?:hep-th_)?[\d.]+)', d.name)[1].replace('_', '/')
    lean = sorted(x for x in set(re.findall(r'[a-z0-9_]+\.lean', ' '.join(re.findall(r'certify_all\.sh(?:[^\n]*\\\n)*[^\n]*', src)))) if (ROOT / 'examples/lean/certificates' / x).exists())
    own = (d / 'results.txt').exists(); summ = re.search(r'(?m)^summary [^:]+: (.*)$', (d / 'results.txt').read_text())[1] if own else ''
    prog, run = (f'comparison/bozhilov/{PROG[pid]}', f'sh comparison/bozhilov/run.sh {pid}') if own else ('comparison/hhl/hhl.escript', 'sh comparison/hhl/run.sh')
    cite = TITLE[meta['source']]
    t = [f'# arXiv:{pid}', '', f'{cite} [arXiv:{pid}](https://arxiv.org/abs/{pid})', '', '| file | content |', '| --- | --- |',
         f'| [{d.name}.pdf]({d.name}.pdf) | the report; also as [Markdown]({d.name}.md) and [LaTeX]({d.name}.tex), built from [the source]({d.name}.src) |']
    if own:
        t += ['| [formulas.config](formulas.config) | the formulas of the paper that are compared: name, LaTeX, and the expression that is computed |', '| [results.txt](results.txt) | the output of the program |',
              f'| {link(PROG[pid], prog, d)} | the program |', f'| {link("rules/" + RULES[pid], "comparison/bozhilov/rules/" + RULES[pid], d)} | where each formula stands in the LaTeX source |']
    else: t += [f'| {link("hhl.escript", prog, d)} | the program, with its formulas |', f'| {link("results", "comparison/hhl/results", d)} | its output |']
    t += [f'| {link(x, "examples/lean/certificates/" + x, d)} | Lean 4 certificate |' for x in lean]
    t += ['', 'Run it, in the main folder of PQCF:', '', '```sh', 'docker build -t pqcf-dev .', run + ' > out.txt'] + ([f'diff out.txt docs/reports/strings/{d.name}/results.txt        # only the time may differ'] if own else [])
    t += [f'LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh {" ".join(lean)}', '```', ''] + ([f'Result: {summ}.', ''] if own else []) + ['The report has the details, in the section "How to reproduce the results".', '']
    (d / 'README.md').write_text('\n'.join(t)); assert lean and '?' not in run
    rows.append((year(pid), pid, f'| [{pid}](https://arxiv.org/abs/{pid}) | {cite} | [folder]({d.name}) | [report]({d.name}/{d.name}.pdf) | ' + (f'[formulas]({d.name}/formulas.config) | [results]({d.name}/results.txt) | ' if own else f'| {link("results", "comparison/hhl/results", S)} | ') + f'{link(prog.split("/")[-1], prog, S)} |'))
(S / 'README.md').write_text('\n'.join(['# The papers of P. Bozhilov', '', 'One folder for each paper, from the oldest to the newest. It has the report, the formulas that are compared, the output, and a README with the commands.',
    'The programs serve several papers and are in [comparison/bozhilov](../../../comparison/bozhilov); the Lean 4 certificates are in [examples/lean/certificates](../../../examples/lean/certificates).',
    'What was found in each paper is in the table of [docs/reports](../README.md#string-theory).', '', '| arXiv | paper | folder | report | formulas | results | program |', '| --- | --- | --- | --- | --- | --- | --- |'] + [r[2] for r in sorted(rows)] + ['']))
print(len(rows), 'folders')
