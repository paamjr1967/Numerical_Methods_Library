"""On-screen documentation: comments that the authors of the GNU Scientific Library wrote above each function."""
import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__)); HOME = _os.path.abspath(_os.environ.get('GSL_HOME', 'gsl-2.9')); W = _os.path.abspath(_os.environ.get('GSL_WORK', 'gsl-work'))
import json, re, sys, glob, os
SRC, S = sys.argv[1], sys.argv[2]; C = json.load(open(SRC + '/nmlib/data/gsl.json')); SIG = json.load(open(W + '/sig.json')); P = json.load(open(W + '/purp.json')); need = {}
for k, c in C.items():
    for f in [c.get('fn') or k] + c['uses'] + [k]: need.setdefault(f, 1)
def tidy(t):
    L = [re.sub(r'^\s*\*+ ?', '', l).rstrip() for l in t.split('\n')]; 
    while L and not L[0].strip(): L.pop(0)
    while L and not L[-1].strip(): L.pop()
    return '\n'.join(L)
D = {}
for f in glob.glob(S + '/**/*.c', recursive=True):
    if '/test' in f or 'gslinc' in f: continue
    t = open(f, errors='replace').read()
    for m in re.finditer(r'/\*((?:(?!\*/).)*)\*/\s*(?:static\s+)?[\w\s\*]*?\b(gsl_\w+)\s*\(', t, re.S):
        n, x = m.group(2), tidy(m.group(1))
        if n in need and len(x) > 25 and 'Copyright' not in x and 'free software' not in x and not x.startswith(('---', '===')) and len(x) < 6000 and not re.match(r'\w+/\w+\.c', x): D.setdefault(n, x)
B = {}
for n in need:
    b = re.sub(r'_e$', '', n)
    if n not in D and b in P and P[b] and not re.match(r'\w+/\w+\.c$', P[b]): D[n] = P[b]
    if n in SIG:
        T = {'gsl_sf_result*': 'result'}; B[n] = '%s (%s)' % (n, ', '.join(p[0] for p in SIG[n]['p'] if p[0]))
print(len(need), 'functions,', len(D), 'with comments')
json.dump({'text': D, 'call': B, 'file': {n: SIG[n]['f'] for n in need if n in SIG}}, open(SRC + '/nmlib/data/gsl_docs.json', 'w'), ensure_ascii=False, separators=(',', ':'))
