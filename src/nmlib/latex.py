"""Two-way conversion between the visual equation editor (LaTeX) and expression text."""
import ast, re
from .expr import FUN, SPECIAL, normalise, ExpressionError

GREEK = 'alpha beta gamma delta epsilon zeta eta theta kappa lambda mu nu xi rho sigma tau phi chi psi omega Gamma Delta Theta Lambda Phi Psi Omega Sigma'.split()
TOK = re.compile(r'\s*(\\[A-Za-z]+|\\.|[0-9]+(?:\.[0-9]*)?|\.[0-9]+|[A-Za-z]|[{}^_()\[\]|+\-*/=<>,!;:\'])')
ALIAS = {'arcsin': 'asin', 'arccos': 'acos', 'arctan': 'atan', 'arsinh': 'asinh', 'arcosh': 'acosh', 'artanh': 'atanh', 'lg': 'log10', 'exponentialE': 'e', 'imaginaryI': 'complex(0,1)', 'infty': 'inf', 'pi': 'pi', 'varphi': 'phi', 'varepsilon': 'epsilon', 'Gamma': 'gamma'}
SKIP = {'\\left', '\\right', '\\,', '\\;', '\\:', '\\!', '\\ ', '\\displaystyle', '\\mleft', '\\mright', '\\limits', '\\nolimits', '\\quad'}

class _Tex:
    def __init__(self, s, names=(), arrays=()):
        self.t = []; p = 0; s = s.replace('\\placeholder{}', '\\placeholder')
        while p < len(s):
            m = TOK.match(s, p)
            if not m:
                if not s[p:].strip(): break
                raise ExpressionError('Unsupported symbol "%s"' % s[p])
            p = m.end()
            if m.group(1) not in SKIP: self.t.append(m.group(1))
        self.i = 0; self.arrays = {a.lower() for a in arrays}; self.names = sorted((n for n in names if len(n) > 1), key=len, reverse=True)
    def pk(self, k=0): return self.t[self.i+k] if self.i+k < len(self.t) else ''
    def nx(self): self.i += 1; return self.t[self.i-1]
    def ex(self, c):
        if self.pk() != c: raise ExpressionError('Expected %s' % c)
        self.i += 1
    def group(self):
        """{...} or a single token"""
        if self.pk() == '{': self.nx(); r = self.rel(('}',)); self.ex('}'); return r
        c = self.nx() if self.pk() else ''
        if c.isdigit() and len(c) > 1: self.i -= 1; self.t[self.i:self.i+1] = [c[0], c[1:]]; self.i += 1      # \frac12
        if c == '\\placeholder' or not c: raise ExpressionError('An empty box remains in the equation')
        self.i -= 1; return self.atom()
    def raw(self):
        self.ex('{'); r = ''
        while self.pk() and self.pk() != '}': r += self.nx()
        self.ex('}'); return r
    def rel(self, stop):
        a = self.sum(stop)
        while self.pk() in ('=', '<', '>', '\\le', '\\ge', '\\leq', '\\geq', '\\lt', '\\gt', '\\ne', '\\neq', ','):
            o = self.nx(); a += {'=': ' = ', '<': ' < ', '>': ' > ', '\\lt': ' < ', '\\gt': ' > ', ',': ', '}.get(o, ' <= ' if 'l' in o else ' >= ' if 'g' in o else ' != ') + self.sum(stop)
        return a
    def sum(self, stop):
        r = ''
        if self.pk() in ('+', '-'): r = '-' if self.nx() == '-' else ''
        r += self.term(stop)
        while self.pk() in ('+', '-') and self.pk(): r += ' ' + self.nx() + ' ' + self.term(stop)
        return r
    def term(self, stop):
        r = self.factor()
        while self.pk() and self.pk() not in stop and self.pk() not in ('+', '-', '=', '<', '>', ',', ')', ']', '}', '\\le', '\\ge', '\\leq', '\\geq', '\\lt', '\\gt', '\\ne', '\\neq'):
            if self.pk() == 'd' and 'd' in stop: break
            if self.pk() in ('*', '\\cdot', '\\times', '\\ast'): self.nx(); r += '*' + self.factor()
            elif self.pk() in ('/', '\\div'): self.nx(); r += '/' + self.factor()
            else: r += '*' + self.factor()
        return r
    def factor(self):
        a = self.atom()
        while self.pk() in ('^', '!'):
            if self.nx() == '!': a = 'factorial(%s)' % a; continue
            e = self.group(); a = '%s^%s' % (a, e if re.fullmatch(r'[\w.]+', e) else '(%s)' % e)
        return a
    def paren(self):
        if self.pk() == '(': self.nx(); r = self.rel((')',)); self.ex(')'); return r
        return self.factor()
    def sub(self, n):
        if self.pk() != '_': return n
        self.nx(); s = self.group(); s = s.replace('*', '') if n.lower() not in self.arrays else s
        return '%s[%s]' % (n, s) if n.lower() in self.arrays else n + s
    def fn(self, n):
        p = None
        if n == 'log' and self.pk() == '_': self.nx(); b = self.group(); return 'log(%s, %s)' % (self.paren(), b)
        if self.pk() == '^': self.nx(); p = self.group()
        if p == '-1' and 'a' + n in FUN: n, p = 'a' + n, None
        r = '%s(%s)' % (n, self.paren()); return r if p is None else '%s^%s' % (r, p)
    def atom(self):
        c = self.nx() if self.pk() else ''
        if not c or c == '\\placeholder': raise ExpressionError('An empty box remains in the equation')
        if c[0].isdigit() or c[0] == '.':
            return c
        if c == '(': r = self.rel((')',)); self.ex(')'); return '(%s)' % r
        if c == '[': r = self.rel((']',)); self.ex(']'); return '(%s)' % r
        if c == '{': r = self.rel(('}',)); self.ex('}'); return '(%s)' % r
        if c in ('|', '\\vert', '\\lvert'):
            r = self.rel(('|', '\\vert', '\\rvert')); self.nx(); return 'abs(%s)' % r
        if c == '-': return '-' + self.factor()
        if c.isalpha():
            for n in self.names:                       # multi-letter names typed as single letters
                if ''.join(self.t[self.i-1:self.i-1+len(n)]).lower() == n.lower(): self.i += len(n) - 1; return self.sub(n)
            for n in sorted(FUN, key=len, reverse=True):
                if len(n) > 1 and ''.join(self.t[self.i-1:self.i-1+len(n)]) == n and self.pk(len(n)-1) == '(': self.i += len(n) - 1; return self.fn(n)
            return self.sub(c)
        n = c[1:]
        if n in ('frac', 'dfrac', 'tfrac'):
            a, b = self.group(), self.group(); w = lambda x: x if re.fullmatch(r'[\w.]+(\([^()]*\))?', x) else '(%s)' % x
            return '(%s/%s)' % (w(a), w(b))
        if n == 'sqrt':
            if self.pk() == '[': self.nx(); k = self.rel((']',)); self.ex(']'); return '(%s)^(1/(%s))' % (self.group(), k)
            return 'sqrt(%s)' % self.group()
        if n in ('mathrm', 'operatorname', 'mathit', 'text', 'mathbf'):
            q = self.raw(); q = ALIAS.get(q, q)
            return self.fn(q) if q.lower() in FUN or self.pk() == '(' else self.sub(q)
        if n in ('int', 'sum', 'prod'):
            lo = hi = None
            while self.pk() in ('_', '^'):
                if self.nx() == '_': lo = self.group()
                else: hi = self.group()
            if lo is None or hi is None: raise ExpressionError('Fill in both limits')
            if n == 'int':
                body = self.sum(('d', '\\differentialD', '\\mathrm'))
                if self.pk() == '\\mathrm': self.nx(); self.raw()
                elif self.pk() in ('d', '\\differentialD'): self.nx()
                else: raise ExpressionError('The integral needs dx')
                return 'integral(%s, %s, %s, %s)' % (body, self.sub(self.nx().lstrip('\\')), lo, hi)
            v, _, a = lo.partition('='); return '%s(%s, %s, %s, %s)' % (n, self.term(()), v.strip(), a.strip(), hi)
        if n in ('ln', 'exp') or ALIAS.get(n, n) in FUN and n != 'Gamma' and ALIAS.get(n, n) not in ('gamma',): return self.fn(ALIAS.get(n, n))
        if n in ('Gamma', 'gamma') and self.pk() == '(': return self.fn('gamma')
        if n in ALIAS: return ALIAS[n]
        if n in GREEK: return self.sub(n)
        raise ExpressionError('Unsupported symbol "%s"' % c)

def to_text(tex, names=(), arrays=()):
    """LaTeX produced by the equation editor -> expression text"""
    p = _Tex(tex, names, arrays); r = p.rel(())
    if p.pk(): raise ExpressionError('Unexpected "%s"' % p.pk())
    r = re.sub(r'\((\([^()]*\))\)', r'\1', r)
    return r[1:-1] if r.startswith('(') and _wraps(r) else r
def _wraps(r):
    d = 0
    for i, c in enumerate(r):
        d += (c == '(') - (c == ')')
        if d == 0: return i == len(r) - 1
    return False

def to_latex(src):
    """expression text -> LaTeX shown by the equation editor"""
    if not src.strip(): return ''
    try: t = ast.parse(normalise(src.strip()))
    except SyntaxError: raise ExpressionError('Syntax error')
    P = {ast.Add: 1, ast.Sub: 1, ast.Mult: 2, ast.Div: 5, ast.Pow: 4}
    def nm(s):
        m = re.match(r'^([A-Za-z]+?)(\d+)$', s); 
        if m: return '%s_{%s}' % (nm(m.group(1)), m.group(2))
        if s == 'pi' or s in GREEK: return '\\' + s + ' '
        if s == 'inf': return '\\infty '
        return s if len(s) == 1 else '\\mathrm{%s}' % s
    def w(n, p=0):
        if isinstance(n, ast.Constant):
            m = re.match(r'^([\d.]+)e([+-]?\d+)$', repr(n.value)); return '%s\\cdot 10^{%d}' % (m.group(1), int(m.group(2))) if m else repr(n.value)
        if isinstance(n, ast.Name): return nm(n.id)
        if isinstance(n, ast.UnaryOp): r = '-' + w(n.operand, 2); return '\\left(%s\\right)' % r if p > 1 else r
        if isinstance(n, ast.Subscript):
            i = n.slice.elts if isinstance(n.slice, ast.Tuple) else [n.slice]; return '%s_{%s}' % (w(n.value), ','.join(w(k) for k in i))
        if isinstance(n, ast.BinOp):
            o = type(n.op); q = P.get(o)
            if o is ast.Mult and isinstance(n.left, ast.Call) and n.left.func.id in ('sum', 'prod'): n = ast.BinOp(n.right, n.op, n.left) if not (isinstance(n.right, ast.Call) and n.right.func.id in ('sum', 'prod')) else n
            if q is None: raise ExpressionError('Operator not available in the visual editor')
            if o is ast.Div: return '\\frac{%s}{%s}' % (w(n.left), w(n.right))
            if o is ast.Pow: return '%s^{%s}' % (w(n.left, 5), w(n.right))
            r = {ast.Add: '%s+%s', ast.Sub: '%s-%s', ast.Mult: '%s\\cdot %s'}[o] % (w(n.left, q), w(n.right, q + (o is ast.Sub))); return '\\left(%s\\right)' % r if p > q else r
        if isinstance(n, ast.Call):
            f = n.func.id; a = [w(x) for x in n.args]
            if f == 'sqrt': return '\\sqrt{%s}' % a[0]
            if f == 'abs': return '\\left|%s\\right|' % a[0]
            if f == 'exp': return '\\exp\\left(%s\\right)' % a[0]
            if f == 'integral' and len(a) == 4: return '\\int_{%s}^{%s}%s\\,\\mathrm{d}%s' % (a[2], a[3], a[0], a[1])
            if f in ('sum', 'prod') and len(a) == 4: return '\\%s_{%s=%s}^{%s}%s' % (f, a[1], a[2], a[3], w(n.args[0], 2))
            t = {'gamma': '\\Gamma', 'asin': '\\arcsin', 'acos': '\\arccos', 'atan': '\\arctan'}.get(f, '\\' + f if f in ('sin', 'cos', 'tan', 'sinh', 'cosh', 'tanh', 'ln', 'log', 'cot', 'sec', 'csc') else '\\operatorname{%s}' % f)
            return '%s\\left(%s\\right)' % (t, ','.join(a))
        raise ExpressionError('This line cannot be shown in the visual editor')
    s = t.body[0]
    if len(t.body) == 1 and isinstance(s, ast.Assign): return w(s.targets[0]) + '=' + w(s.value)
    if len(t.body) == 1 and isinstance(s, ast.Expr): return w(s.value)
    raise ExpressionError('This line cannot be shown in the visual editor')
