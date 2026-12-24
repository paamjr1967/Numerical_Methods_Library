"""Requests of the user interface, independent of how Python is hosted (phone browser or local server)."""
import json, math, re, sys, os
from pathlib import Path
from nmlib import engine, expr, latex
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

def _plain(v):
    if isinstance(v, bool) or v is None or isinstance(v, (int, str)): return v
    if isinstance(v, complex): return [_plain(v.real), _plain(v.imag)]
    return v if math.isfinite(v) else ('NaN' if v != v else 'Infinity' if v > 0 else '-Infinity')
def _back(v, t):
    if t == 'C' and isinstance(v, list): return complex(float(v[0]), float(v[1]))
    return float(v) if isinstance(v, str) and v in ('NaN', 'Infinity', '-Infinity') else v

def index(p):
    g = guided_index()
    r = [[k, c['name'], c['purpose'], c['cat'], int(c['user']), c['lib'], int(k in engine.EXAMPLES), int(k in g)] for k, c in engine.CATALOG.items()]
    r += [[k, k, c['purpose'], c['cat'], 1, c['lib'], 1, 0] for k, c in engine.GSL.items()]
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
    if p['id'] in engine.GSL: return _gsl(p['id'])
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
            'user': c['user'], 'args': f, 'guided': k in guided_index(), 'example': k in engine.EXAMPLES}
def _gsl(k):
    c = engine.GSL[k]; f = []
    for a in c['args']:
        q = dict(a); q['example'] = q.pop('ex'); q['default'] = q['example'] if 'choices' in a or a['k'] == 's' and a['t'] == 'I' else ''
        if a['k'] == 'f':
            s = a['sig']; arr = [x['n'].lower() for x in s['args'] if x['k'] == 'a']; q['call'] = '%s(%s)' % (a['n'], ', '.join(x['n'] for x in s['args'])); q['names'] = [x['n'].lower() for x in s['args']]; q['arrays'] = arr
            q['help'] = ('Type the value of %s. ' % q['call'] if s['kind'] == 'F' else 'Type one assignment per line for %s. ' % q['call']) + ('Subscripts start at 1, for example %s[1]. ' % arr[0] if arr else '')
        f.append(q)
    return {'id': k, 'name': k, 'purpose': c['purpose'], 'cat': [[x, engine.CLASSES.get(x, '')] for x in c['cat']], 'lib': c['lib'], 'kind': c['kind'], 'ret': c['ret'], 'user': True, 'args': f, 'guided': False, 'example': True}
def _gsl_docs(k):
    c = engine.GSL[k]; d = gslrun.documentation(); L = [c['purpose']]
    if 'nat' in c: L.append('In the calculator and inside other expressions: %s(%s)' % (k, ', '.join(a['n'] for a in c['args'])))
    fs = list(dict.fromkeys([c['fn']] if 'fn' in c else [k] + c['uses'])); fs = [f for f in fs if f in d['call']]
    if fs: L.append('FUNCTIONS OF THE LIBRARY THAT ARE USED')
    for f in fs: L.append(d['call'][f] + '\nsource: ' + d['file'][f] + ('\n\n' + d['text'][f] if f in d['text'] else ''))
    t = [[a['n'], 'function' if a['k'] == 'f' else 'optional input' if a.get('opt') else 'input', 'user function' if a['k'] == 'f' else 'one of: ' + ', '.join(a['choices']) if 'choices' in a else {'I': 'integer', 'D': 'real', 'C': 'complex', 'S': 'text'}[a['t']], '' if a['k'] != 'a' else 'table' if len(a['d']) == 2 else 'list'] for a in c['args']]
    return {'title': k, 'signature': 'GNU Scientific Library 2.9, translated to Python', 'table': t, 'doc': '\n\n'.join(L), 'refs': 'Galassi, M. et al., GNU Scientific Library Reference Manual, https://www.gnu.org/software/gsl/'}
def docs(p):
    if p['id'] in engine.GSL: return _gsl_docs(p['id'])
    k = p['id'].lower(); d = dict(engine.docs(k)); d['signature'] = '%s(%s)' % (engine.CATALOG[k]['name'], ', '.join(a['n'] for a in engine.CATALOG[k]['args']))
    d['table'] = [[a['n'], {'i': 'input', 'o': 'output', 'io': 'input / output'}[a['i']] if a['k'] != 'f' else 'function', {'I': 'integer', 'R': 'real', 'D': 'real', 'C': 'complex', 'L': 'logical', 'S': 'text'}[a['t']] if a['k'] != 'f' else 'user function',
                   '×'.join(('' if x[0] == '1' else x[0] + ':') + x[1] for x in a['d']) if a['k'] == 'a' else ''] for a in engine.CATALOG[k]['args']]
    return d

def _display(out, p):
    st, dg = p.get('format', 'standard'), p.get('digits', 6); F = lambda v, t: engine.fmt(_back(v, t), st, dg)
    for o in out: o['d'] = F(o['v'], o['t']) if o['k'] == 's' else [[F(x, o['t']) for x in r] for r in o['v']]
    return out
def run(p):
    r = engine.call(p['id'], p['values']); out = []
    for o in r['outputs']:
        o['v'] = _plain(o['v']) if o['k'] == 's' else [[_plain(x) for x in q] for q in o['v']]; out.append(o)
    res = {'outputs': _display(out, p), 'messages': r['messages']}
    if p['id'] in engine.GSL:
        t = next((o for o in out if o.get('columns') and o['n'] in ('solution', 'interpolation', 'fit', 'histogram', 'transform', 'result', 'L-curve', 'spectrum')), None)
        if t and len(t['v']) > 1: res['plot'] = {'type': '2d', 'curves': _curves(t)}
    return res
def _curves(t):
    c = t['columns']; x = next(i for i, n in enumerate(c) if n != 'position'); keep = [i for i in range(len(c)) if i > x and c[i] not in ('residual', 'from', 'to', 'phase', 'scale', 'outlier', 'cumulative')][:6]
    if t['n'] == 'result': keep = [i for i in range(1, len(c)) if c[i] in ('x', 'result')]; x = 0
    return [{'label': c[i], 'x': [q[x] for q in t['v']], 'y': [q[i] if not isinstance(q[i], str) else None for q in t['v']]} for i in keep]
def reformat(p): return {'outputs': _display(p['outputs'], p)}

def calc(p):
    s = p['expression'].strip(); env = {k.lower(): _back(v, 'C' if isinstance(v, list) else 'D') for k, v in p.get('vars', {}).items()}
    m = re.match(r'^([A-Za-z]\w*)\s*=(?!=)\s*(.+)$', s, re.S); name = None
    if m: name, s = m.group(1).lower(), m.group(2)
    if name in expr.CON or name in expr.FUN: raise ValueError('"%s" is reserved' % name)
    f = expr.compile_expr(s, list(env)); v = f(*env.values())
    if isinstance(v, complex) and v.imag == 0: v = v.real
    return {'value': _plain(v), 'type': 'C' if isinstance(v, complex) else 'D', 'display': engine.fmt(v, p.get('format', 'standard'), p.get('digits', 6)), 'name': name, 'mathml': _mm(p['expression'])}
def _mm(s):
    try: return expr.mathml(s)
    except Exception: return ''
def equation(p): return {'mathml': expr.mathml(p['expression'])}
def to_latex(p): return {'latex': latex.to_latex(p['expression'])}
def from_latex(p):
    t = latex.to_text(p['latex'], p.get('names', ()), p.get('arrays', ())); return {'expression': t, 'mathml': _mm(t)}

def _num(p, k): return float(engine.number(p[k], 'D'))
def _safe(f, *a):
    try: v = f(*a); v = v.real if isinstance(v, complex) and v.imag == 0 else v; return float(v) if not isinstance(v, complex) and math.isfinite(v) else None
    except (ArithmeticError, ValueError, OverflowError): return None
def plot2(p):
    a, b = _num(p, 'a'), _num(p, 'b'); n = max(2, min(int(p.get('n') or 400), 5000)); cur = []
    if not a < b: raise ValueError('The lower limit must be smaller than the upper limit')
    for s in [q for q in re.split(r'[\n;]', p['expression']) if q.strip()]:
        if s.count('|') == 0 and re.match(r'^\s*\(.*,.*\)\s*$', s):            # parametric curve (x(t), y(t))
            d = 0; q = s.strip()[1:-1]; cut = next(i for i, c in enumerate(q) if (d := d + (c == '(') - (c == ')')) == 0 and c == ',')
            fx, fy = expr.compile_expr(q[:cut], ['t']), expr.compile_expr(q[cut+1:], ['t']); t = [a + (b - a)*i/n for i in range(n + 1)]
            cur.append({'label': s.strip(), 'x': [_safe(fx, u) for u in t], 'y': [_safe(fy, u) for u in t]}); continue
        s = re.sub(r'^\s*(y|f\(x\))\s*=(?!=)', '', s); f = expr.compile_expr(s, ['x']); x = [a + (b - a)*i/n for i in range(n + 1)]; cur.append({'label': s.strip(), 'x': x, 'y': [_safe(f, u) for u in x]})
    if not any(v is not None for c in cur for v in c['y']): raise ValueError('The function has no real values in this interval')
    return {'type': '2d', 'curves': cur}
def plot3(p):
    a, b, c, d = (_num(p, k) for k in 'abcd'); n = max(5, min(int(p.get('n') or 40), 120))
    if not (a < b and c < d): raise ValueError('Each lower limit must be smaller than the upper limit')
    f = expr.compile_expr(re.sub(r'^\s*z\s*=(?!=)', '', p['expression']), ['x', 'y']); x = [a + (b - a)*i/n for i in range(n + 1)]; y = [c + (d - c)*i/n for i in range(n + 1)]
    return {'type': '3d', 'x': x, 'y': y, 'z': [[_safe(f, u, v) for u in x] for v in y], 'label': p['expression'].strip()}

def _nml():
    try: import nml; return nml
    except ImportError: raise ValueError('The guided forms need NumPy, which is not installed. All library routines work without it.')
def guided(p):
    g = guided_index()[p['id']]; return {**g, 'id': p['id'], 'full': p['id'] in engine.CATALOG}
def guided_run(p):
    n = _nml(); out = n.calculate(p['id'], p['params']); st, dg = p.get('format', 'standard'), p.get('digits', 6); o = []
    for k, v in out['summary'].items(): o.append({'n': k, 'k': 's', 't': 'S' if isinstance(v, str) else 'L' if isinstance(v, bool) else 'I' if isinstance(v, int) else 'D', 'v': v})
    if out['rows']: o.append({'n': 'Table', 'k': 'm', 't': 'D', 'v': out['rows'], 'columns': out['columns']})
    r = {'outputs': _display(o, p), 'messages': []}; q = out.get('plot')
    if q: r['plot'] = {'type': '2d', 'curves': [{'label': q['ylabel'], 'x': q['x'], 'y': q['y']}]} if q['type'] == 'line' else {'type': '3d', 'x': q['x'], 'y': q['y'], 'z': q['z'], 'label': 'f(x, y)'}
    return r

ROUTES = {f.__name__: f for f in (index, routine, docs, run, reformat, calc, equation, to_latex, from_latex, plot2, plot3, guided, guided_run)}
def handle(name, payload):
    """JSON text in, JSON text out"""
    try: return json.dumps({'ok': ROUTES[name](json.loads(payload) if isinstance(payload, str) else payload)}, allow_nan=False)
    except RecursionError: return json.dumps({'error': 'The expression is too deeply nested'})
    except (ValueError, ArithmeticError, TypeError, KeyError, SyntaxError, IndexError) as e: return json.dumps({'error': str(e).strip("'") or type(e).__name__})
    except Exception as e: return json.dumps({'error': str(e) if type(e).__name__ == 'LinAlgError' else 'Unexpected failure: ' + type(e).__name__})
