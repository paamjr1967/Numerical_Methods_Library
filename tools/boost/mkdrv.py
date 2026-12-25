"""Writes the C++ file whose functions are translated, from scalars.txt, dists.txt and algorithms.hpp."""
import re, json, sys, os
H = os.path.dirname(os.path.abspath(__file__)); T = {'': 'double', 'i': 'int', 'u': 'unsigned', 'c': 'std::complex<double>'}
def rows(f): return [[c.strip() for c in l.split('|')] for l in open(H + '/' + f) if l.strip() and l[0] != '#']
meta = []; o = [open(H + '/prelude.hpp').read()]
def add(n, args, ex, purpose, cat, example, ret='double', body=None):
    o.append('%s boost_%s(%s) { %s }' % (ret, n, ', '.join('%s %s' % (T[t], a) for a, t in args), body or 'return %s;' % ex)); meta.append(dict(name='boost_' + n, args=args, purpose=purpose, cat=cat, ex=example, kind='s', ret='C' if 'complex' in ret else 'D'))
CX = {'spherical_harmonic', 'cyl_hankel_1', 'cyl_hankel_2', 'sph_hankel_1', 'sph_hankel_2', 'c_acos', 'c_asin', 'c_atan', 'c_acosh', 'c_asinh', 'c_atanh', 'c_sinc_pi', 'c_sinhc_pi'}
for n, a, e, p, c, x in rows('scalars.txt'):
    args = [(q.split(':')[0].strip(), q.split(':')[1].strip() if ':' in q else '') for q in a.split(',')]
    add(n, args, 'boost::math::' + e if re.match(r'[a-z]', e) and not e.startswith(('boost::', 'drv::', 'double(')) else e, p, c, [v.strip() for v in x.split(',')], 'std::complex<double>' if n in CX else 'double')
D = [('pdf', 'x', 'pdf(d, x)', 'Probability {m} of the {t} distribution'), ('logpdf', 'x', 'logpdf(d, x)', 'Logarithm of the probability {m} of the {t} distribution'), ('cdf', 'x', 'cdf(d, x)', 'Cumulative distribution function of the {t} distribution'), ('logcdf', 'x', 'logcdf(d, x)', 'Logarithm of the cumulative distribution function of the {t} distribution'),
     ('sf', 'x', 'cdf(complement(d, x))', 'Upper tail probability (1 - cdf) of the {t} distribution'), ('quantile', 'prob', 'quantile(d, prob)', 'Quantile (inverse of the cdf) of the {t} distribution'), ('isf', 'tail', 'quantile(complement(d, tail))', 'Quantile from the upper tail probability of the {t} distribution'), ('hazard', 'x', 'hazard(d, x)', 'Hazard function of the {t} distribution'), ('chf', 'x', 'chf(d, x)', 'Cumulative hazard function of the {t} distribution')]
for n, ps, ctor, title, disc, x in rows('dists.txt'):
    P = [q.strip().split('=') for q in ps.split(',')]; par = [(a, '') for a, _ in P]; ex = [v for _, v in P]
    ctor = ctor if ctor.startswith('drv') else 'boost::math::' + ctor
    for f, v, e, pur in D:
        add('%s_%s' % (n, f), [(v, '')] + par, None, pur.format(m='mass' if disc == '1' else 'density', t=title), 'L5A2' if v != 'x' else 'L5A1', [x if v == 'x' else '0.25'] + ex, body='auto d = %s; return boost::math::%s;' % (ctor, e))
    o.append('Rows boost_%s_distribution(%s) { auto d = %s; return drv::describe(d, points, %s); }' % (n, ', '.join('double ' + a for a, _ in P) + ', int points', ctor, 'true' if disc == '1' else 'false'))
    meta.append(dict(name='boost_%s_distribution' % n, args=[[a, ''] for a, _ in P] + [['points', 'i']], purpose='Properties, table and curve of the %s distribution' % title, cat='L5A1', ex=ex + ['60'], kind='dist', disc=int(disc)))
o.append('}')
# ---------------------------------------------------------------- complete problems: comments of algorithms.hpp
A = open(H + '/algorithms.hpp').read().split('\n'); CT = {'double': ('s', 'D'), 'int': ('s', 'I'), 'unsigned': ('s', 'I'), 'Cx': ('s', 'C'), 'Vec': ('a', 'D'), 'CVec': ('a', 'C'), 'Rows': ('m', 'D'), 'Fn': ('f', '1'), 'Fn2': ('f', '1'), 'FnC': ('f', 'C'), 'FnV': ('f', 'V'), 'FnVV': ('f', 'VV'), 'bool': ('s', 'B')}
def cut(s):
    r = []; d = 0; b = ''
    for c in s:
        if c in '<(': d += 1
        if c in '>)': d -= 1
        if c == ',' and d == 0: r.append(b.strip()); b = ''
        else: b += c
    return r + [b.strip()]
def signature(name, a, t):
    if t != 'VV': return dict(kind='F', args=[dict(n=x.strip().replace('[]', ''), k='a' if '[]' in x else 's', t='C' if t == 'C' else 'D', i='i') for x in a.split(',')])
    x, y = a.split(';'); return dict(kind='S', args=[dict(n=x.strip().replace('[]', ''), k='a', t='D', i='i'), dict(n=y.strip().replace('[]', ''), k='a', t='D', i='o')])
nalg = 0
for i, l in enumerate(A):
    if i < 5 or not l.startswith('//@'): continue
    pur, cat, outs, ex = [x.strip() for x in l[3:].split('|')]; hlp = []; j = i + 1
    while A[j].startswith('//#'): hlp.append(A[j][3:].strip()); j += 1
    m = re.match(r'(.+?) (boost_\w+)\((.*?)\) \{', A[j])
    if not m: raise SystemExit('? ' + A[j][:200])
    ret, name, par = m.groups(); par = [p.replace('const ', '').replace('&', '').rsplit(' ', 1) for p in cut(par)]
    E = [q.strip() for q in re.split(r';\s*(?=\??\w+(?:\([^)]*\))?\s*=(?:\s|$))', ex)]; args = []
    if len(E) != len(par): raise SystemExit('%s: %d examples for %d arguments' % (name, len(E), len(par)))
    for (t, n), q in zip(par, E):
        g = re.match(r'(\??)(\w+)(?:\(([^)]*)\))?\s*=\s*(.*)$', q, re.S); opt, en, fa, v = g.groups(); k, tt = CT[t.strip()]
        if en != n: raise SystemExit('%s: %s and %s' % (name, en, n))
        a = dict(n=n, k=k, t=tt, ex=v)
        if opt: a['opt'] = True
        if t.strip() == 'unsigned': a['u'] = True
        if k == 'f': a['sig'] = signature(n, fa, tt); a['t'] = 'C' if tt == 'C' else 'D'; a['ex'] = v.replace('\\n', '\n')
        elif ' of ' in v and k == 's': v, c = v.split(' of ', 1) if not v.startswith('conjugate') else (v, v); a['choices'] = [x.strip() for x in c.split(';' if ';' in c else ',')]; a['ex'] = v.strip(); assert a['ex'] in a['choices'], (name, v)
        elif k in 'am': a['k'] = 'a'; a['d'] = 2 if k == 'm' else 1; a['ex'] = [[y.strip() for y in x.split(',')] for x in v.split(';')] if k == 'm' else [y.strip() for y in v.split(',')] if v else []
        args.append(a)
    O = cut(outs.replace('[', '<').replace(']', '>')); R = [CT[x.replace('std::', '')] for x in cut(ret[11:-1])] if ret.startswith('std::tuple') else [CT[ret]]
    if len(O) != len(R): raise SystemExit('%s: %d names for %d results' % (name, len(O), len(R)))
    out = []
    for x, (k, t) in zip(O, R):
        q = dict(n=x.split('<')[0].strip(), k=k, t=t)
        if '<' in x: q['columns'] = [y.strip() for y in x.split('<')[1].rstrip('>').split(',')]
        out.append(q)
    meta.append(dict(name=name, args=args, purpose=pur, cat=cat, kind='alg', out=out, tuple=ret.startswith('std::tuple'), help=' '.join(hlp))); nalg += 1
json.dump(meta, open(sys.argv[1] + '/meta.json', 'w'), indent=0); open(sys.argv[1] + '/driver.cpp', 'w').write('\n'.join(o) + '\n' + '#include "algorithms.hpp"\n'); print(len(meta) - nalg, 'scalar functions and distributions,', nalg, 'complete problems')
