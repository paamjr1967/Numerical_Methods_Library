"""Table with the module that holds each translated function."""
import json, re, sys
from pathlib import Path
R = Path(sys.argv[1]) / 'nmlib/gsl'; X = {}
for p in sorted(R.rglob('*.py')):
    m = '.'.join(p.relative_to(R).with_suffix('').parts)
    if m.endswith('__init__') or m in ('_types', '_rt', '_test'): continue
    for n in re.findall(r'^(?:def |class )?(gsl_\w+)(?=,| = |\(|:)', p.read_text(encoding='utf-8'), re.M): X.setdefault(n, m)
X.update(dict.fromkeys(('gsl_bst_rb', 'gsl_bst_avl', 'gsl_bst_allocator', 'gsl_bst_trav', 'gsl_bst_workspace'), '_bst'))
(R.parent / 'data/gsl_index.json').write_text(json.dumps(X, separators=(',', ':'), sort_keys=True)); print(len(X), 'names')
