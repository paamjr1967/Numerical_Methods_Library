"""Requests of the user interface, independent of how Python is hosted (phone browser or local server)."""
import json, math, re, struct, sys, os
from pathlib import Path
from nmlib import engine, expr, latex, precision
gslrun = engine.gslrun

VERSION = '1.0.0'
HERE = Path(__file__).resolve().parent
_guided = None
def guided_index():
    """menu of the short guided forms; read without importing NumPy"""
    global _guided
    if _guided is None:
        with open(HERE / 'guided.json', encoding='utf-8') as f: _guided = json.load(f)
    return _guided

def _type(p):
    """numerical type of the real numbers chosen by the user, binary64 when the request does not say it"""
    return precision.check(p.get('type') or precision.DEFAULT)
def _library(p): return precision.engine(_type(p))
def _is_complex(v): return isinstance(v, complex) or hasattr(v, 'imag') and hasattr(v, 'T')
def _plain(v):
    """value for the interface: a number of JavaScript, or a text that keeps all the digits of the other types"""
    if isinstance(v, bool) or v is None or isinstance(v, (int, str)): return v
    if _is_complex(v): return [_plain(v.real), _plain(v.imag)]
    if v != v: return 'NaN'
    if v in (math.inf, -math.inf): return 'Infinity' if v > 0 else '-Infinity'
    return v if isinstance(v, float) else str(v)
def _back(v, t, name=precision.DEFAULT):
    if t not in ('R', 'D', 'C') or v is None or isinstance(v, bool): return v
    R = precision.real(name); f = lambda x: R(x) if isinstance(x, str) else x if isinstance(x, int) else R(repr(x))
    if isinstance(v, list): return (complex if name == precision.DEFAULT else precision.kit(name).C)(f(v[0]), f(v[1]))
    return f(v)
def _point(v):
    """coordinate of a graph"""
    if isinstance(v, str):
        try: v = float(v)
        except ValueError: return None
    return v if v is not None and math.isfinite(v) else None
def _word(v):
    """interchange encoding of a real number, in hexadecimal"""
    return struct.pack('>d', v).hex() if isinstance(v, float) else v.bits_hex() if hasattr(v, 'bits_hex') else None

def index(p):
    g = guided_index()
    r = [[k, c['name'], c['purpose'], c['cat'], int(c['user']), c['lib'], int(k in engine.EXAMPLES), int(k in g)] for k, c in engine.CATALOG.items()]
    r += [[k, k, c['purpose'], c['cat'], 1, c['lib'], 1, 0] for k, c in engine.MORE.items()]
    return {'version': VERSION, 'routines': r, 'classes': engine.CLASSES, 'guided': [[k, v['category'], v['title'], v['description'], int(k in engine.CATALOG)] for k, v in g.items()],
            'functions': sorted(expr.FUN) + sorted(expr.SPECIAL)}

def _default(c, a):
    """starting value of an input that has no example"""
    n = a['n'].lower()
    if a['t'] == 'S': return ''
    if a['t'] == 'L': return 'true'
    if a['t'] == 'I': return '1' if n.startswith('inc') else '3' if n in ('n', 'm', 'lda', 'nm') else '0'
    return ''
def routine(p):
    if p['id'] in engine.MORE: return _form(p['id'])
    k = p['id'].lower(); c = engine.CATALOG[k]; ex = engine.EXAMPLES.get(k, {}); f = []
    for a in c['args']:
        g = dict(a); g['example'] = ex.get(a['n']); g['default'] = _default(c, a) if a['k'] == 's' else ''
        if a['k'] == 'f' and a.get('sig'):
            s = a['sig']; g['call'] = '%s(%s)' % (a['n'], ', '.join(x['n'] for x in s['args']))
            arr = [x['n'].lower() for x in s['args'] if x['k'] == 'a']
            g['names'] = [x['n'].lower() for x in s['args']]; g['arrays'] = arr
            g['help'] = ('Type the value of %s. ' % g['call'] if s['kind'] == 'F' else 'Type one assignment per line for %s. ' % g['call']) + ('Subscripts start at 1, for example %s[1]. ' % arr[0] if arr else '')
        f.append(g)
    return {'id': k, 'name': c['name'], 'purpose': c['purpose'], 'cat': [[x, engine.CLASSES.get(x, '')] for x in c['cat']], 'lib': c['lib'], 'kind': c['kind'], 'ret': c['ret'],
            'user': c['user'], 'args': f, 'guided': k in guided_index(), 'example': k in engine.EXAMPLES, 'sweep': _sweep(c)}
def _sweep(c):
    """arguments that can vary in the table and graph of a function"""
    if c['kind'] != 'F' or any(a['k'] != 's' for a in c['args']) or c['lib'].startswith(('GSL', 'Boost')) and 'nat' not in c: return []
    return [a['n'] for a in c['args'] if a['t'] in ('R', 'D', 'I') and a['i'] != 'o' and 'choices' not in a]
def _groups(c):
    """lists that belong together are typed side by side in one table"""
    if 'groups' in c: return c['groups']
    r = []; run = []; n = lambda a: len(str(a['ex']).split('\n'))
    for a in c['args'] + [{'k': ''}]:
        ok = a['k'] == 'a' and len(a['d']) == 1 and a['t'] == 'D' and a['ex'] and n(a) > 1
        if ok and (not run or n(run[0]) == n(a)) and len(run) < 5: run.append(a); continue
        if len(run) > 1: r.append([x['n'] for x in run])
        run = [a] if ok else []
    return r
def _form(k):
    c = engine.MORE[k]; f = []
    for a in c['args']:
        q = dict(a); q['label'] = a['n'].replace('_', ' '); q['example'] = q.pop('ex'); q['default'] = q['example'] if 'choices' in a or a['k'] == 's' and a['t'] == 'I' else ''
        if a['k'] == 'f':
            s = a['sig']; arr = [x['n'].lower() for x in s['args'] if x['k'] == 'a']; q['call'] = '%s(%s)' % (a['n'], ', '.join(x['n'] for x in s['args'])); q['names'] = [x['n'].lower() for x in s['args']]; q['arrays'] = arr
            q['help'] = ('Type the value of %s. ' % q['call'] if s['kind'] == 'F' else 'Type one assignment per line for %s. ' % q['call']) + ('Subscripts start at 1, for example %s[1]. ' % arr[0] if arr else '')
        f.append(q)
    return {'id': k, 'name': k, 'purpose': c['purpose'], 'cat': [[x, engine.CLASSES.get(x, '')] for x in c['cat']], 'lib': c['lib'], 'kind': c['kind'], 'ret': c['ret'], 'user': True, 'args': f, 'guided': False, 'example': True,
            'help': c.get('help', ''), 'groups': _groups(c), 'sweep': _sweep(c)}
def _boost_docs(k):
    c = engine.BOOST[k]; return {'title': k, 'signature': 'Boost.Math 1.93.0, translated to Python', 'table': _table(c), 'doc': engine.boostrun.documentation(k), 'refs': 'Agrawal, N., Bikineev, A., Borland, M., Bristow, P. A., Guazzone, M., Kormanyos, C., Holin, H., Lalande, B., Maddock, J., Miller, E., Murphy, J., Pulver, M., Råde, J., Sobotta, B., Sewani, G., Thompson, N., van den Berg, T., Walker, D., Zhang, X. et al., Math Toolkit, https://www.boost.org/doc/libs/latest/libs/math/doc/html/index.html'}
def _table(c): return [[a['n'], 'function' if a['k'] == 'f' else 'optional input' if a.get('opt') else 'input', 'user function' if a['k'] == 'f' else 'one of: ' + ', '.join(a['choices']) if 'choices' in a else {'I': 'integer', 'D': 'real', 'C': 'complex', 'S': 'text'}[a['t']], '' if a['k'] != 'a' else 'table' if len(a['d']) == 2 else 'list'] for a in c['args']]
def _gsl_docs(k):
    if k in engine.BOOST: return _boost_docs(k)
    c = engine.GSL[k]; d = gslrun.documentation(); L = [c['purpose']]
    if 'nat' in c: L.append('In the calculator and inside other expressions: %s(%s)' % (k, ', '.join(a['n'] for a in c['args'])))
    fs = list(dict.fromkeys([c['fn']] if 'fn' in c else [k] + c['uses'])); fs = [f for f in fs if f in d['call']]
    if fs: L.append('FUNCTIONS OF THE LIBRARY THAT ARE USED')
    for f in fs: L.append(d['call'][f] + '\nsource: ' + d['file'][f] + ('\n\n' + d['text'][f] if f in d['text'] else ''))
    t = _table(c)
    return {'title': k, 'signature': 'GNU Scientific Library 2.9, translated to Python', 'table': t, 'doc': '\n\n'.join(L), 'refs': 'Galassi, M. et al., GNU Scientific Library Reference Manual, https://www.gnu.org/software/gsl/'}
def docs(p):
    if p['id'] in engine.MORE: return _gsl_docs(p['id'])
    k = p['id'].lower(); d = dict(engine.docs(k)); d['signature'] = '%s(%s)' % (engine.CATALOG[k]['name'], ', '.join(a['n'] for a in engine.CATALOG[k]['args']))
    d['table'] = [[a['n'], {'i': 'input', 'o': 'output', 'io': 'input / output'}[a['i']] if a['k'] != 'f' else 'function', {'I': 'integer', 'R': 'real', 'D': 'real', 'C': 'complex', 'L': 'logical', 'S': 'text'}[a['t']] if a['k'] != 'f' else 'user function',
                   '×'.join(('' if x[0] == '1' else x[0] + ':') + x[1] for x in a['d']) if a['k'] == 'a' else ''] for a in engine.CATALOG[k]['args']]
    return d

def _display(out, p):
    st, dg = p.get('format', 'standard'), p.get('digits', 6); name = _type(p); E = precision.engine(name); F = lambda v, t: E.fmt(_back(v, t, name), st, dg)
    for o in out: o['d'] = F(o['v'], o['t']) if o['k'] == 's' else [[F(x, o['t']) for x in r] for r in o['v']]
    return out
def run(p):
    r = _library(p).call(p['id'], p['values']); out = []
    for o in r['outputs']:
        if o['k'] == 's' and o['t'] in 'RD' and not isinstance(o['v'], (str, int)): o['hex'] = _word(o['v'])
        o['v'] = _plain(o['v']) if o['k'] == 's' else [[_plain(x) for x in q] for q in o['v']]; out.append(o)
    res = {'outputs': _display(out, p), 'messages': r['messages'], 'type': _type(p)}
    if 'digits' in r: res['digits'] = r['digits']
    if p['id'] in engine.MORE:
        c = engine.MORE[p['id']]; h = c.get('plot'); names = (h['table'],) if h else PLOTTED
        t = next((o for o in out if o.get('columns') and o['n'] in names), None)
        if t and len(t['v']) > 1: res['plot'] = {'type': '2d', 'curves': _curves(t, h) + _data(p, c, t)}
    return res
PLOTTED = ('solution', 'interpolation', 'curve', 'distribution', 'fit', 'histogram', 'transform', 'result', 'L-curve', 'spectrum')
def _curves(t, h=None):
    c = t['columns']
    if h: x, keep = h['x'], h['y']
    else: x = next(i for i, n in enumerate(c) if n != 'position'); keep = [i for i in range(len(c)) if i > x and c[i] not in ('residual', 'from', 'to', 'phase', 'scale', 'outlier', 'cumulative' if t['n'] != 'distribution' else '')][:6]
    if t['n'] == 'result': keep = [i for i in range(1, len(c)) if c[i] in ('x', 'result')]; x = 0
    return [{'label': c[i] if c[x] != 'x' or not h else 'curve', 'x': [_point(q[x]) for q in t['v']], 'y': [_point(q[i]) for q in t['v']], **({'dots': True} if t['n'] == 'fit' and c[i] == 'y' or c[i] == 'probability' else {})} for i in keep]
def _data(p, c, t):
    """points typed by the user, drawn over an interpolated curve"""
    v = p['values']; f = lambda n: [engine.number(x, 'D') for r in engine._cells(v.get(n) or []) for x in r if x != '']
    if not c['lib'].startswith('Boost') or t['n'] != 'curve': return []
    if p['id'] == 'boost_curve_through_points': r = [[engine.number(x, 'D') for x in q] for q in engine._cells(v['points'])]; return [{'label': 'points', 'x': [q[0] for q in r], 'y': [q[1] for q in r], 'dots': True}]
    if 'interpolate' not in p['id']: return []
    y = f('y'); x = f('x') if 'x' in v else [_num(v, 'start') + i*_num(v, 'step') for i in range(len(y))]
    return [{'label': 'data', 'x': x, 'y': y, 'dots': True}]
def sweep(p):
    """values of a function while one argument varies: table and graph"""
    k = p['id'] if p['id'] in engine.MORE else p['id'].lower(); c = engine.MORE.get(k) or engine.CATALOG[k]; A = c['args']; w = p['variable']
    if w not in _sweep(c): raise ValueError('This function has no graph')
    name = _type(p); E = precision.engine(name); R = precision.real(name); num = lambda q, k: E.number(q[k], 'D'); v = p['values']; g = [None if a['n'] == w else 0 if a['i'] == 'o' else E.number(v[a['n']], a['t']) for a in A]; j = next(i for i, a in enumerate(A) if a['n'] == w); whole = A[j]['t'] == 'I'
    if p.get('a') in (None, '') or p.get('b') in (None, ''):
        x = num(v, w); d = abs(x) if x else R(1); a, b = (R(0), max(2*x, R(10))) if whole else (x - d, x + d)
    else: a, b = num(p, 'a'), num(p, 'b')
    if not a < b or abs(b - a) == math.inf: raise ValueError('The lower limit must be smaller than the upper limit')
    n = max(2, min(int(engine.number(p.get('n') or (200 if name == precision.DEFAULT or R.digits10 < 17 else 60), 'I')), 2000)); X = sorted({round(a + (b - a)*i/n) for i in range(n + 1)}) if whole else [a + (b - a)*i/n for i in range(n + 1)]
    f = precision.load(name, 'expr').lib_function(k); rows = []
    for x in X:
        g[j] = x
        try: y = f(*g)
        except (ArithmeticError, ValueError, IndexError, TypeError): y = R('nan')
        rows.append([x, y.real, y.imag] if _is_complex(y) else [x, R(y)])
    m = max(len(r) for r in rows); rows = [r + [R('nan')]*(m - len(r)) for r in rows]
    if all(r[1] != r[1] for r in rows): raise ValueError('The function has no real values in this interval')
    t = {'n': 'table', 'k': 'm', 't': 'D', 'v': [[_plain(x) for x in r] for r in rows], 'columns': [w] + (['value'] if m == 2 else ['real part', 'imaginary part'])}
    q = [{'label': n, 'x': [_point(r[0]) for r in t['v']], 'y': [_point(r[i + 1]) for r in t['v']], **({'dots': True} if whole else {})} for i, n in enumerate(t['columns'][1:])]
    return {'outputs': _display([t], p), 'messages': [], 'plot': {'type': '2d', 'curves': q}, 'a': _plain(a), 'b': _plain(b), 'n': n, 'type': name}
def reformat(p): return {'outputs': _display(p['outputs'], p)}

def calc(p):
    name_ = _type(p); E = precision.engine(name_); X = precision.load(name_, 'expr')
    s = p['expression'].strip(); env = {k.lower(): _back(v, 'C' if isinstance(v, list) else 'D', name_) for k, v in p.get('vars', {}).items()}
    m = re.match(r'^([A-Za-z]\w*)\s*=(?!=)\s*(.+)$', s, re.S); name = None
    if m: name, s = m.group(1).lower(), m.group(2)
    if name in expr.CON or name in expr.FUN: raise ValueError('"%s" is reserved' % name)
    if E.KIT: E.KIT.limit[0] = 999
    f = X.compile_expr(s, list(env)); v = f(*env.values())
    if _is_complex(v) and v.imag == 0: v = v.real
    if E.KIT and isinstance(v, int) and not isinstance(v, bool): v = E.KIT.T(v)
    q = {'value': _plain(v), 'type': 'C' if _is_complex(v) else 'D', 'display': E.fmt(v, p.get('format', 'standard'), p.get('digits', 6)), 'name': name, 'mathml': _mm(p['expression'])}
    if E.KIT and E.KIT.limit[0] < E.KIT.T.digits10: q['digits'] = E.KIT.limit[0]
    return q
def _mm(s):
    try: return expr.mathml(s)
    except Exception: return ''
def equation(p): return {'mathml': expr.mathml(p['expression'])}
def equations(p):
    """preview of each line of a function typed by the user; empty where a line is not an equation"""
    return {'mathml': [_mm(l.strip()) if l.strip() else '' for l in p['lines']]}
def to_latex(p): return {'latex': latex.to_latex(p['expression'])}
def from_latex(p):
    t = latex.to_text(p['latex'], p.get('names', ()), p.get('arrays', ())); return {'expression': t, 'mathml': _mm(t)}

def _num(p, k): return float(engine.number(p[k], 'D'))
def _safe(f, *a):
    try: v = f(*a); v = v.real if _is_complex(v) and v.imag == 0 else v; return _point(float(v)) if not _is_complex(v) else None
    except (ArithmeticError, ValueError, OverflowError): return None
def _graph(p):
    """compiler of expressions and conversion of the coordinates for the numerical type of the graphs"""
    t = _type(p); X = precision.load(t, 'expr'); R = precision.real(t)
    if t == precision.DEFAULT: return X.compile_expr, float
    precision.kit(t).fast = True; return X.compile_expr, R                    # the screen does not need the digits after the first 16
def plot2(p):
    compile_expr, R = _graph(p); a, b = _num(p, 'a'), _num(p, 'b'); n = max(2, min(int(p.get('n') or 400), 5000)); cur = []
    if not a < b: raise ValueError('The lower limit must be smaller than the upper limit')
    for s in [q for q in re.split(r'[\n;]', p['expression']) if q.strip()]:
        if s.count('|') == 0 and re.match(r'^\s*\(.*,.*\)\s*$', s):            # parametric curve (x(t), y(t))
            d = 0; q = s.strip()[1:-1]; cut = next(i for i, c in enumerate(q) if (d := d + (c == '(') - (c == ')')) == 0 and c == ',')
            fx, fy = compile_expr(q[:cut], ['t']), compile_expr(q[cut+1:], ['t']); t = [a + (b - a)*i/n for i in range(n + 1)]
            cur.append({'label': s.strip(), 'x': [_safe(fx, R(u)) for u in t], 'y': [_safe(fy, R(u)) for u in t]}); continue
        s = re.sub(r'^\s*(y|f\(x\))\s*=(?!=)', '', s); f = compile_expr(s, ['x']); x = [a + (b - a)*i/n for i in range(n + 1)]; cur.append({'label': s.strip(), 'x': x, 'y': [_safe(f, R(u)) for u in x]})
    if not any(v is not None for c in cur for v in c['y']): raise ValueError('The function has no real values in this interval')
    return {'type': '2d', 'curves': cur}
def plot3(p):
    compile_expr, R = _graph(p); a, b, c, d = (_num(p, k) for k in 'abcd'); n = max(5, min(int(p.get('n') or 40), 120))
    if not (a < b and c < d): raise ValueError('Each lower limit must be smaller than the upper limit')
    f = compile_expr(re.sub(r'^\s*z\s*=(?!=)', '', p['expression']), ['x', 'y']); x = [a + (b - a)*i/n for i in range(n + 1)]; y = [c + (d - c)*i/n for i in range(n + 1)]
    return {'type': '3d', 'x': x, 'y': y, 'z': [[_safe(f, R(u), R(v)) for u in x] for v in y], 'label': p['expression'].strip()}

def _nml():
    try: import nml; return nml
    except ImportError: raise ValueError('The guided forms need NumPy, which is not installed. All library routines work without it.')
def guided(p):
    g = guided_index()[p['id']]; return {**g, 'id': p['id'], 'full': p['id'] in engine.CATALOG}
def guided_run(p):
    n = _nml(); out = n.calculate(p['id'], p['params']); st, dg = p.get('format', 'standard'), p.get('digits', 6); o = []
    for k, v in out['summary'].items(): o.append({'n': k, 'k': 's', 't': 'S' if isinstance(v, str) else 'L' if isinstance(v, bool) else 'I' if isinstance(v, int) else 'D', 'v': v})
    if out['rows']: o.append({'n': 'Table', 'k': 'm', 't': 'D', 'v': out['rows'], 'columns': out['columns']})
    r = {'outputs': _display(o, {**p, 'type': None}), 'messages': [] if _type(p) == precision.DEFAULT else ['The quick solvers always use binary64. The complete form of each method uses the selected numerical type.']}; q = out.get('plot')
    if q: r['plot'] = {'type': '2d', 'curves': [{'label': q['ylabel'], 'x': q['x'], 'y': q['y']}]} if q['type'] == 'line' else {'type': '3d', 'x': q['x'], 'y': q['y'], 'z': q['z'], 'label': 'f(x, y)'}
    return r

def types(p):
    """parameters of the numerical types, for the settings page"""
    return {'default': precision.DEFAULT, 'types': [precision.properties(n) for n in precision.FORMATS]}
def encode(p):
    """interchange encoding of a number in every type"""
    from nmlib import fpa
    r = []
    for n in precision.FORMATS:
        T = precision.kit(n).T if n != precision.DEFAULT else fpa.make(n, python=True); E = precision.engine(n)
        v = T(precision.text(E.number(p['value'], 'D'))); a = v.to_decimal() if v.isfinite() else v; e = str(a) if len(str(a)) < 60 else ''
        r.append({'name': n, 'value': str(v), 'hex': v.bits_hex(), 'exact': e})
    return {'encodings': r}

ROUTES = {f.__name__: f for f in (index, routine, docs, run, reformat, calc, equation, equations, to_latex, from_latex, plot2, plot3, guided, guided_run, sweep, types, encode)}
def handle(name, payload):
    """JSON text in, JSON text out"""
    for k in precision._kits.values(): k.fast = False
    try: return json.dumps({'ok': ROUTES[name](json.loads(payload) if isinstance(payload, str) else payload)}, allow_nan=False)
    except RecursionError: return json.dumps({'error': 'The expression is too deeply nested'})
    except (ValueError, ArithmeticError, TypeError, KeyError, SyntaxError, IndexError) as e: return json.dumps({'error': str(e).strip("'") or type(e).__name__})
    except Exception as e: return json.dumps({'error': str(e) if type(e).__name__ == 'LinAlgError' else 'Unexpected failure: ' + type(e).__name__})
