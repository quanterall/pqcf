#!/usr/bin/env python3
"""labels.py ID=FILE.aux ..: the printed equation numbers, from the .aux files pdflatex writes for the papers' sources, as Erlang terms (labels.config)"""
import re, sys
print('%% {Paper, [{Label in the LaTeX source, printed number}]}; made by tools/labels.py')
for a in sys.argv[1:]:
    i, f = a.split('=', 1)
    l = re.findall(r'^\\newlabel\{([^}"]*)\}\{\{([\dA-Z.]+)\}', open(f, errors='replace').read(), re.M)
    print('{"%s", [%s]}.' % (i, ', '.join('{"%s", "%s"}' % x for x in l)))
