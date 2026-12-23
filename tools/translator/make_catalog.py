import os
OUTDIR = os.environ.get('NML_OUT', '../../src')
import json, re, os
from meta import CAT
D = OUTDIR + '/nmlib/data/'
g = {}; cur = None
for l in open(os.path.join(os.environ.get('SLATEC_HOME', 'slatec'), 'gams')):
    m = re.match(r'^([A-Z][A-Z0-9]*)\.\s+(.*)$', l.rstrip())
    if m: cur = m.group(1); g[cur] = m.group(2)
    elif cur and l.startswith('     '): g[cur] += ' ' + l.strip()
    else: cur = None
g = {k: re.sub(r'\s*\((?:e\.g\.|search|see).*$', '', v) for k, v in g.items()}
used = {c for r in CAT.values() for c in r['cat']}; keep = {k: v for k, v in g.items() if any(u.startswith(k) for u in used)}
json.dump(keep, open(D + 'gams.json', 'w'), separators=(',', ':'))
def ev(e, env):
    try: return int(eval(e.lower(), {'__builtins__': {}, 'max': max, 'min': min, 'mod': lambda a, b: a % b}, env))
    except Exception: return None
docs = {}; idx = {}
for n, c in CAT.items():
    env = {a['n'].lower(): 7 for a in c['args'] if a['k'] == 's' and a['t'] == 'I'}
    for a in c['args']:
        if a['k'] != 'a' or len(a['d']) != 1 or a['d'][0][1] not in ('*', '1'): continue
        A = re.escape(a['n']); T = r'(?:INTEGER|REAL|DOUBLE PRECISION|COMPLEX|LOGICAL|dimension|vector)'
        for m in re.finditer(r'\b%s\s*(?:[-:=]*\s*(?:is an?\s+)?%s\s*(?:of)?)?\s*\(([^()=]*(?:\([^()]*\)[^()=]*)*)\)' % (A, T), c['doc'], re.I):
            e = re.sub(r'\s+', '', m.group(1)).replace('/', '//')
            if re.search(r'(\d)([A-Z(])', e, re.I): e = re.sub(r'(\d)([A-Z(])', r'\1*\2', e, flags=re.I)
            if e and not e.isdigit() and ',' not in e.replace('max(', '').replace('MAX(', '') + '' and ev(e, env) and ev(e, env) > 0: a['dd'] = e.lower(); break
        if 'dd' not in a and 'n' in env and ('BLAS' in c['lib'] or c['cat'] and c['cat'][0].startswith('D1')):
            inc = 'inc' + a['n'].lower()[-1:]
            if inc in env: a['dd'] = '1+(n-1)*abs(%s)' % inc
        if 'dd' not in a and re.search(r'\b%s\b[^.]{0,60}(?:length|dimension|dimensioned|size)\s*(?:of\s+|at least\s+|\.GE\.\s*)*N\b' % A, c['doc'], re.I) and 'n' in env: a['dd'] = 'n'
    for q in {'CGEEV': 'A E V', 'CHIEV': 'A V', 'SGEEV': 'E V'}.get(c['name'], '').split():
        for a in c['args']:
            if a['n'] == q: a['cx'] = 1
    docs[n] = {k: c[k] for k in ('doc', 'keywords', 'author', 'refs', 'type', 'calls', 'file')}
    idx[n] = {k: c[k] for k in ('name', 'purpose', 'cat', 'lib', 'kind', 'ret', 'args', 'user')}
json.dump(idx, open(D + 'catalog.json', 'w'), separators=(',', ':')); json.dump(docs, open(D + 'docs.json', 'w'), separators=(',', ':'))
if not os.path.exists(D + 'examples.json'): open(D + 'examples.json', 'w').write('{}')
print(len(keep), 'classes; doc dims', sum('dd' in a for c in idx.values() for a in c['args']), 'of', sum(a['k'] == 'a' and len(a['d']) == 1 and a['d'][0][1] in '*1' for c in idx.values() for a in c['args']))
