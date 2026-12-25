"""meta.json (written by mkdrv.py) -> catalogue of the forms, src/nmlib/data/boost.json.  MIT License."""
import json, re, sys
from pathlib import Path
META, API, OUT = sys.argv[1:4]
src = {}; cur = None
for l in Path(API).read_text().split('\n'):
    m = re.match(r'(def|class) (\w+)', l)
    if m: cur = m.group(2); src[cur] = [set(), set()]; continue
    if cur is None: continue
    m = re.match(r'\s+from \.([\w.]+) import', l)
    if m and not m.group(1).startswith('_'): src[cur][0].add(m.group(1).replace('.', '/'))
    src[cur][1] |= set(re.findall(r'\b([A-Za-z_]\w*)\(', l))
def files(n, seen=None):
    seen = seen if seen is not None else set()
    if n in seen or n not in src: return set()
    seen.add(n); r = set(src[n][0])
    for k in src[n][1]:
        if k in src: r |= files(k, seen)
    return r
CURVES = {'curve', 'solution', 'fit', 'transform', 'distribution', 'values'}; GROUPS = {'boost_interpolate': [['x', 'y']], 'boost_interpolate_hermite': [['x', 'y', 'dy', 'd2y', 'd3y']], 'boost_minimum_global': [['lower', 'upper', 'initial_guess']], 'boost_hamiltonian': [['p0', 'q0']],
    'boost_correlation': [['x', 'y']], 'boost_mean_test': [['x', 'y']], 'boost_signal_to_noise': [['signal', 'noisy']], 'boost_distances': [['u', 'v']], 'boost_hyperexponential': [['probabilities', 'rates']], 'boost_quaternion': [['a', 'b']], 'boost_octonion': [['a', 'b']], 'boost_polynomial': [['A', 'B']], 'boost_polynomial_values': [['P', 'Q']], 'boost_hypergeometric_pfq': [['a', 'b']]}
PLOT = {'boost_curve_through_points': dict(table='curve', x=1, y=[2]), 'boost_fft': dict(table='transform', x=0, y=[3]), 'boost_daubechies_filters': dict(table='transform', x=0, y=[1, 2])}
WHOLE = {'boost_primes', 'boost_number_expansion'}
cat = {}
for m in json.load(open(META)):
    c = dict(name=m['name'], purpose=m['purpose'], cat=[m['cat']], lib='Boost.Math 1.93.0', kind='F' if m['kind'] == 's' else 'S', ret=m.get('ret'), args=[], user=True, form={'s': 'value', 'dist': 'distribution', 'alg': 'problem'}[m['kind']])
    if m['kind'] == 'alg':
        for a in m['args']:
            q = dict(n=a['n'], t='S' if 'choices' in a else a['t'], i='i', k=a['k'])
            for k in ('opt', 'u', 'choices', 'sig'):
                if k in a: q[k] = a[k]
            if a['k'] == 'f': q['sig'] = dict(a['sig'], t=a['t'])
            if a['k'] == 'a': q['d'] = [['1', '*']]*a['d']; q['ex'] = '\n'.join('\t'.join(r) for r in a['ex']) if a['d'] == 2 else '\n'.join(a['ex'])
            else: q['ex'] = a['ex']
            c['args'].append(q)
        c['out'] = m['out']; c['tuple'] = m['tuple']
        if m['help']: c['help'] = m['help']
        if m['name'] in GROUPS: c['groups'] = GROUPS[m['name']]
        if m['name'] in PLOT: c['plot'] = PLOT[m['name']]
        if m['name'] in WHOLE: c['whole'] = 1
        n = [i for i, a in enumerate(m['args']) if a['n'] == 'curve_points']
        if n: c['points'] = n[0]
    else:
        for (n, t), x in zip(m['args'], m['ex']):
            q = dict(n=n, t={'': 'D', 'i': 'I', 'u': 'I', 'c': 'C'}[t], i='i', k='s', ex=x)
            if t == 'u': q['u'] = True
            c['args'].append(q)
        if m['kind'] == 's': c['nat'] = m['name']
        else: c['disc'] = m['disc']; c['points'] = len(c['args']) - 1
    c['src'] = sorted(files(m['name'])); cat[m['name']] = c
Path(OUT).write_text(json.dumps(cat, separators=(',', ':'), ensure_ascii=False)); print(len(cat), 'forms;', sum('nat' in c for c in cat.values()), 'functions for the calculator;', sum(not c['src'] for c in cat.values()), 'without source')
