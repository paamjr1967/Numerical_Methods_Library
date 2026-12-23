"""Fortran 77 -> pure Python source translator used to build Numerical_Methods_Library.

Every actual argument is passed as a reference pair (storage_list, offset), which
reproduces Fortran call-by-reference and sequence association exactly.  GO TO
statements are removed by structural rewriting; whatever cannot be structured is
emitted as a small label-dispatch loop.
"""
import re, sys, os, json
from collections import defaultdict

# ------------------------------------------------------------------ reader
def logical_lines(text):
    out = []; cur = None
    for raw in text.split('\n'):
        raw = raw.rstrip('\r\n').expandtabs(6)
        if not raw.strip() or raw[0] in 'Cc*!': continue
        line = raw[:72].ljust(72)
        if line[5] not in ' 0' and line[:5].strip() == '' and cur is not None:
            cur[1] += line[6:]
        else:
            if cur: out.append(cur)
            cur = [line[:5].strip(), line[6:]]
    if cur: out.append(cur)
    return out

def squeeze(s):
    """drop blanks outside strings, upper-case, replace strings by @k@"""
    out = []; strs = []; i = 0; n = len(s)
    while i < n:
        c = s[i]
        if c == "'":
            j = i + 1; b = ''
            while j < n:
                if s[j] == "'":
                    if j + 1 < n and s[j+1] == "'": b += "'"; j += 2; continue
                    break
                b += s[j]; j += 1
            out.append('@%d@' % len(strs)); strs.append(b); i = j + 1
        else:
            if c != ' ': out.append(c.upper())
            i += 1
    return ''.join(out), strs

def split0(s, sep=','):
    out = []; d = 0; cur = ''
    for c in s:
        if c == '(': d += 1
        elif c == ')': d -= 1
        if c == sep and d == 0: out.append(cur); cur = ''
        else: cur += c
    out.append(cur); return out

def match_paren(s, i):
    d = 0
    for j in range(i, len(s)):
        if s[j] == '(': d += 1
        elif s[j] == ')':
            d -= 1
            if d == 0: return j
    raise SyntaxError('paren ' + s)

# ------------------------------------------------------------------ expressions
TOK = re.compile(r"""(?P<str>@\d+@)|(?P<dot>\.(?:EQ|NE|LT|LE|GT|GE|AND|OR|NOT|EQV|NEQV|TRUE|FALSE)\.)
 |(?P<num>(?:\d+\.(?!(?:EQ|NE|LT|LE|GT|GE|AND|OR|EQV|NEQV)\.)\d*|\.\d+|\d+)(?:[ED][+-]?\d+)?)
 |(?P<name>[A-Z][A-Z0-9_$]*)|(?P<op>\*\*|//|[-+*/(),:=])""", re.X)
def tokenize(s):
    pos = 0; out = []
    while pos < len(s):
        m = TOK.match(s, pos)
        if not m: raise SyntaxError('token %r in %r' % (s[pos:pos+10], s))
        out.append((m.lastgroup, m.group())); pos = m.end()
    out.append(('end', '')); return out

class P:
    def __init__(self, s, strs): self.t = tokenize(s); self.i = 0; self.strs = strs
    def pk(self): return self.t[self.i][1]
    def nx(self): self.i += 1; return self.t[self.i-1]
    def ex(self, v):
        if self.pk() != v: raise SyntaxError('expected %s got %s in %s' % (v, self.pk(), self.t))
        self.i += 1
    def parse(self):
        e = self.eqv()
        if self.t[self.i][0] != 'end': raise SyntaxError('trailing %s' % (self.t[self.i:],))
        return e
    def _l(self, ops, sub):
        a = sub()
        while self.pk() in ops:
            o = self.nx()[1]; a = ('bin', o, a, sub())
        return a
    def eqv(self): return self._l(('.EQV.', '.NEQV.'), self.or_)
    def or_(self): return self._l(('.OR.',), self.and_)
    def and_(self): return self._l(('.AND.',), self.not_)
    def not_(self):
        if self.pk() == '.NOT.': self.nx(); return ('un', '.NOT.', self.not_())
        return self.rel()
    def rel(self):
        a = self.cat()
        if self.pk() in ('.EQ.', '.NE.', '.LT.', '.LE.', '.GT.', '.GE.'):
            o = self.nx()[1]; return ('bin', o, a, self.cat())
        return a
    def cat(self): return self._l(('//',), self.add)
    def add(self):
        if self.pk() in '+-' and self.pk():
            o = self.nx()[1]; a = self.mul()
            a = ('un', '-', a) if o == '-' else a
        else: a = self.mul()
        while self.pk() in ('+', '-'):
            o = self.nx()[1]; a = ('bin', o, a, self.mul())
        return a
    def mul(self): return self._l(('*', '/'), self.pow_)
    def pow_(self):
        a = self.prim()
        if self.pk() == '**':
            self.nx()
            if self.pk() in ('-', '+'):
                o = self.nx()[1]; b = self.pow_(); b = ('un', '-', b) if o == '-' else b
            else: b = self.pow_()
            return ('bin', '**', a, b)
        return a
    def prim(self):
        k, v = self.nx()
        if k == 'num':
            if 'D' in v: return ('num', v, 'D')
            if '.' in v or 'E' in v: return ('num', v, 'R')
            return ('num', v, 'I')
        if k == 'str': return ('str', self.strs[int(v[1:-1])])
        if v == '.TRUE.': return ('log', True)
        if v == '.FALSE.': return ('log', False)
        if v == '(':
            e = self.eqv()
            if self.pk() == ',':
                self.nx(); f = self.eqv(); self.ex(')'); return ('cplx', e, f)
            self.ex(')'); return ('par', e)
        if k == 'name':
            r = ('name', v)
            if self.pk() == '(':
                self.nx(); args = []
                r = ('call', v, args)
                if self.pk() == ')': self.nx()
                else:
                    a = self.arg()
                    if a[0] == 'rng': self.ex(')'); return ('substr', ('name', v), a[1], a[2])
                    args.append(a)
                    while self.pk() == ',': self.nx(); args.append(self.arg())
                    self.ex(')')
                if self.pk() == '(':
                    self.nx(); a = self.arg(); self.ex(')'); return ('substr', r, a[1], a[2])
            return r
        raise SyntaxError('prim %s %s' % (v, self.t))
    def arg(self):
        lo = None
        if self.pk() != ':': lo = self.eqv()
        if self.pk() == ':':
            self.nx(); hi = None if self.pk() == ')' else self.eqv()
            return ('rng', lo, hi)
        return lo

# ------------------------------------------------------------------ units
TYPES = [('DOUBLEPRECISION', 'D'), ('INTEGER', 'I'), ('REAL', 'R'), ('COMPLEX', 'C'), ('LOGICAL', 'L'), ('CHARACTER', 'S')]
class Sym:
    __slots__ = ('name','type','dims','clen','dummy','ext','intr','param','isfunc','used_as_func','store','off','modified','boxed','static','data','common','eq')
    def __init__(s, n):
        s.name=n; s.type=None; s.dims=None; s.clen=None; s.dummy=None; s.ext=s.intr=s.isfunc=s.used_as_func=False
        s.param=None; s.store=None; s.off=0; s.modified=False; s.boxed=False; s.static=False; s.data=None; s.common=None; s.eq=None

class Unit:
    def __init__(self, name, kind, args, rtype):
        self.name, self.kind, self.args, self.rtype = name, kind, args, rtype
        self.syms = {}; self.impl = {}; self.formats = {}; self.sfuncs = {}; self.commons = []; self.equivs = []
        self.save_all = False; self.datas = []; self.body = None; self.calls = []; self.lib = None
    def sym(self, n):
        if n not in self.syms: self.syms[n] = Sym(n)
        return self.syms[n]
    def typ(self, n):
        s = self.syms.get(n)
        if s and s.type: return s.type
        c = n[0]
        return self.impl.get(c) or ('I' if c in 'IJKLMN' else 'R')

def parse_file(text):
    lines = logical_lines(text); units = []; u = None; flat = None
    for lab, raw in lines:
        if re.match(r'\s*FORMAT\s*\(', raw, re.I):
            u.formats[lab] = raw[raw.index('(')+1: raw.rstrip().rindex(')')].strip(); continue
        s, strs = squeeze(raw)
        if not s: continue
        if u is None:
            m = re.match(r'^(DOUBLEPRECISION|INTEGER|REAL|COMPLEX|LOGICAL|CHARACTER(?:\*\d+|\*\(\*\))?)?FUNCTION([A-Z][A-Z0-9_]*)\((.*)\)$', s)
            if m:
                t = m.group(1); u = Unit(m.group(2), 'F', [a for a in m.group(3).split(',') if a], None)
                sy = u.sym(u.name); sy.isfunc = True
                if t:
                    if t.startswith('CHARACTER'): sy.type = 'S'; sy.clen = ('num', t[10:] or '1', 'I') if t[10:] != '(*)' else None
                    else: sy.type = dict(TYPES)[t]
            else:
                m = re.match(r'^(SUBROUTINE|PROGRAM)([A-Z][A-Z0-9_]*)(?:\((.*)\))?$', s)
                if not m: raise SyntaxError('unit start ' + s)
                u = Unit(m.group(2), 'S' if m.group(1) == 'SUBROUTINE' else 'P', [a for a in (m.group(3) or '').split(',') if a], None)
            for i, a in enumerate(u.args): u.sym(a).dummy = i
            flat = []; continue
        if s == 'END':
            u.body = structure(flat); units.append(u); u = None; continue
        st = parse_stmt(u, s, strs, flat)
        if st is not None: flat.append((lab or None, st))
    return units

def is_assign(s):
    d = 0
    for i, c in enumerate(s):
        if c == '(': d += 1
        elif c == ')': d -= 1
        elif c == '=' and d == 0:
            if len(split0(s[i+1:])) > 1: return None
            if re.match(r'^[A-Z][A-Z0-9_$]*$', s[:i]): return i
            m = re.match(r'^[A-Z][A-Z0-9_$]*\(', s[:i])
            if m:
                e = match_paren(s, m.end()-1)
                if e == i-1: return i
                if s[e+1] == '(' and match_paren(s, e+1) == i-1: return i
            return None
    return None

def decl_item(u, s, strs):
    m = re.match(r'^([A-Z][A-Z0-9_$]*)(?:\*(\d+|\(.*?\)))?', s); n = m.group(1); rest = s[m.end():]
    clen = m.group(2); dims = None
    if rest.startswith('('):
        e = match_paren(rest, 0); dims = []
        for d in split0(rest[1:e]):
            p = split0(d, ':')
            lo = P(p[0], strs).parse() if len(p) == 2 else ('num', '1', 'I')
            hi = None if p[-1] == '*' else P(p[-1], strs).parse()
            dims.append((lo, hi))
        rest = rest[e+1:]
        if rest.startswith('*'): clen = rest[1:]
    return n, dims, clen

def parse_clen(c, strs):
    if c in ('*', '(*)'): return None
    return P(c, strs).parse()

def parse_stmt(u, s, strs, flat, nested=False):
    E = lambda t: P(t, strs).parse()
    i = is_assign(s)
    if i is not None:
        lhs = E(s[:i]); rhs = E(s[i+1:])
        if lhs[0] == 'call' and not flat and not nested:
            sy = u.syms.get(lhs[1])
            if not (sy and sy.dims is not None):
                u.sfuncs[lhs[1]] = ([a[1] for a in lhs[2]], rhs); return None
        return ('assign', lhs, rhs)
    if s.startswith('IF('):
        e = match_paren(s, 2); c = E(s[3:e]); r = s[e+1:]
        if r == 'THEN': return ('IFTHEN', c)
        if re.match(r'^\d+,\d+,\d+$', r): return ('arith', c, r.split(','))
        return ('IF', [[c, [(None, parse_stmt(u, r, strs, flat, True))]]], None)
    if s.startswith('ELSEIF('):
        e = match_paren(s, 6); return ('ELSEIF', E(s[7:e]))
    if s == 'ELSE': return ('ELSE',)
    if s == 'ENDIF': return ('ENDIF',)
    if s == 'CONTINUE': return ('nop',)
    m = re.match(r'^DO(\d+),?([A-Z][A-Z0-9_]*)=(.*)$', s)
    if m:
        p = split0(m.group(3)); return ('DOSTART', m.group(1), m.group(2), E(p[0]), E(p[1]), E(p[2]) if len(p) > 2 else None)
    m = re.match(r'^GOTO(\d+)$', s)
    if m: return ('goto', m.group(1))
    m = re.match(r'^GOTO\(([\d,]+)\),?(.*)$', s)
    if m: return ('cgoto', m.group(1).split(','), E(m.group(2)))
    m = re.match(r'^GOTO([A-Z][A-Z0-9_]*)(?:,?\(([\d,]+)\))?$', s)
    if m: return ('agoto', m.group(1), m.group(2).split(',') if m.group(2) else None)
    m = re.match(r'^ASSIGN(\d+)TO([A-Z][A-Z0-9_]*)$', s)
    if m: return ('lassign', m.group(1), m.group(2))
    if s.startswith('CALL'):
        m = re.match(r'^CALL([A-Z][A-Z0-9_]*)(\(.*\))?$', s)
        a = E(m.group(1) + (m.group(2) or '()')); return ('call', a[1], a[2] if a[0] == 'call' else [a])
    if s == 'RETURN': return ('return',)
    if s.startswith('STOP'): return ('stop', s[4:])
    m = re.match(r'^(WRITE|READ|OPEN|CLOSE|REWIND|BACKSPACE|ENDFILE)(.*)$', s)
    if m:
        k, r = m.group(1), m.group(2)
        if r.startswith('('):
            e = match_paren(r, 0); ctl = split0(r[1:e]); items = r[e+1:]
        else: ctl = [r]; items = ''
        kw = {}; pos = 0
        for c in ctl:
            mm = re.match(r'^([A-Z]+)=(.*)$', c)
            if mm: kw[mm.group(1)] = mm.group(2)
            else: kw[('UNIT', 'FMT')[pos]] = c; pos += 1
        for a in kw:
            if kw[a] == '*' or (a in ('FMT', 'ERR', 'END') and kw[a].isdigit()): kw[a] = ('lab', kw[a])
            else: kw[a] = E(kw[a])
        return ('io', k, kw, io_items(items, strs) if items else [])
    if s.startswith('PRINT'):
        p = split0(s[5:]); f = p[0]
        return ('io', 'WRITE', {'UNIT': ('lab', '*'), 'FMT': ('lab', f) if f == '*' or f.isdigit() else E(f)}, io_items(','.join(p[1:]), strs) if p[1:] else [])
    # ---- declarations
    if s.startswith('IMPLICIT'):
        for part in split0(s[8:]):
            for t, c in TYPES:
                if part.startswith(t):
                    for r in split0(part[part.index('(')+1:-1]):
                        a, _, b = r.partition('-')
                        for o in range(ord(a), ord(b or a)+1): u.impl[chr(o)] = c
        return None
    for t, c in TYPES:
        if s.startswith(t):
            r = s[len(t):]; dcl = '1'
            if c == 'S' and r.startswith('*'):
                if r[1] == '(':
                    e = match_paren(r, 1); dcl = r[1:e+1]; r = r[e+1:]
                else:
                    m = re.match(r'\*(\d+)', r); dcl = m.group(1); r = r[m.end():]
                r = r.lstrip(',')
            for it in split0(r):
                n, d, cl = decl_item(u, it, strs); sy = u.sym(n); sy.type = c
                if d: sy.dims = d
                if c == 'S': sy.clen = parse_clen(cl or dcl, strs)
            return None
    if s.startswith('DIMENSION'):
        for it in split0(s[9:]): n, d, _ = decl_item(u, it, strs); u.sym(n).dims = d
        return None
    if s.startswith('EXTERNAL'):
        for n in s[8:].split(','): u.sym(n).ext = True
        return None
    if s.startswith('INTRINSIC'):
        for n in s[9:].split(','): u.sym(n).intr = True
        return None
    if s.startswith('PARAMETER'):
        for it in split0(s[10:-1]):
            n, _, v = it.partition('='); u.sym(n).param = E(v)
        return None
    if s.startswith('SAVE'):
        if s == 'SAVE': u.save_all = True
        for n in filter(None, s[4:].split(',')):
            if not n.startswith('/'): u.sym(n).static = True
        return None
    if s.startswith('COMMON'):
        r = s[6:]; blk = ''
        if not r.startswith('/'): r = '//' + r
        for m in re.finditer(r'/([A-Z0-9_]*)/([^/]*)', r):
            vs = []
            for it in split0(m.group(2).rstrip(',')):
                n, d, _ = decl_item(u, it, strs)
                if d: u.sym(n).dims = d
                u.sym(n); vs.append(n)
            u.commons.append((m.group(1) or 'BLANK', vs))
        return None
    if s.startswith('EQUIVALENCE'):
        for g in split0(s[11:]): u.equivs.append([E(x) for x in split0(g[1:-1])])
        return None
    if s.startswith('DATA'):
        r = s[4:]
        while r:
            r = r.lstrip(','); a = r.index('/'); b = r.index('/', a+1)
            vals = []
            for v in split0(r[a+1:b]):
                m = re.match(r'^([A-Z0-9_]+)\*(.+)$', v); rep = ('num', '1', 'I')
                if m: rep = E(m.group(1)); v = m.group(2)
                vals.append((rep, E(v)))
            u.datas.append((io_items(r[:a], strs), vals)); r = r[b+1:]
        return None
    raise SyntaxError('statement ' + s)

def io_items(s, strs):
    out = []
    for it in split0(s):
        if it.startswith('(') and match_paren(it, 0) == len(it)-1:
            parts = split0(it[1:-1])
            k = next((i for i, p in enumerate(parts) if re.match(r'^[A-Z][A-Z0-9_]*=', p)), None)
            if k is not None:
                v, _, lo = parts[k].partition('=')
                out.append(('ido', io_items(','.join(parts[:k]), strs), v, P(lo, strs).parse(), P(parts[k+1], strs).parse(),
                            P(parts[k+2], strs).parse() if len(parts) > k+2 else None)); continue
        out.append(P(it, strs).parse())
    return out

# ------------------------------------------------------------------ block structure
def structure(flat):
    root = []; stack = [('top', root)]
    for lab, st in flat:
        k = st[0]; cur = stack[-1][1]
        if k == 'IFTHEN':
            br = []; node = ['IF', [[st[1], br]], None]; cur.append((lab, node)); stack.append(('if', br, node))
        elif k == 'ELSEIF':
            node = stack.pop()[2]; br = []; node[1].append([st[1], br]); stack.append(('if', br, node))
        elif k == 'ELSE':
            node = stack.pop()[2]; br = []; node[2] = br; stack.append(('if', br, node))
        elif k == 'ENDIF':
            stack.pop()
            if lab: stack[-1][1].append((lab, ('nop',)))
        elif k == 'DOSTART':
            br = []; node = ['DO', st[2], st[3], st[4], st[5], br, st[1]]; cur.append((lab, node)); stack.append(('do', br, node, st[1]))
        else:
            cur.append((lab, list(st)))
            while lab and stack[-1][0] == 'do' and stack[-1][3] == lab: stack.pop()
            continue
        if lab and k == 'ENDIF':
            while stack[-1][0] == 'do' and stack[-1][3] == lab: stack.pop()
    assert len(stack) == 1, 'unclosed block'
    return root

def kids(st):
    if st[0] == 'IF': return [b for _, b in st[1]] + ([st[2]] if st[2] else [])
    if st[0] == 'DO': return [st[5]]
    if st[0] == 'LOOP': return [st[2]]
    return []
def refs_stmt(st, acc):
    k = st[0]
    if k == 'goto': acc[st[1]] += 1
    elif k == 'cgoto':
        for l in st[1]: acc[l] += 1
    elif k == 'arith':
        for l in st[2]: acc[l] += 1
    elif k == 'lassign': acc[st[1]] += 1
    elif k == 'agoto':
        for l in st[2] or []: acc[l] += 1
    for b in kids(st):
        for _, s in b: refs_stmt(s, acc)
    return acc
def refs(lst):
    a = defaultdict(int)
    for _, s in lst: refs_stmt(s, a)
    return a
def labels_in(lst, acc=None):
    acc = set() if acc is None else acc
    for l, s in lst:
        if l: acc.add(l)
        for b in kids(s): labels_in(b, acc)
    return acc

def negate(c):
    while c[0] == 'par': c = c[1]
    if c[0] == 'un' and c[1] == '.NOT.': return c[2]
    inv = {'.EQ.': '.NE.', '.NE.': '.EQ.'}
    if c[0] == 'bin' and c[1] in inv: return ('bin', inv[c[1]], c[2], c[3])
    return ('un', '.NOT.', ('par', c))

JUMP = ('goto', 'return', 'stop', 'agoto', 'arith')
def inline_tails(body, total):
    """move or copy short label segments that end in RETURN to their GO TO sites"""
    def sites(lst, l, acc):
        for i, (_, s) in enumerate(lst):
            if s[0] == 'goto' and s[1] == l: acc.append((lst, i))
            for b in kids(s): sites(b, l, acc)
        return acc
    def visit(lst):
        for i in range(len(lst)-1, -1, -1):
            l, s = lst[i]
            for b in kids(s):
                if visit(b): return True
            if not l or not total[l]: continue
            j = i
            while j < len(lst) and lst[j][1][0] not in ('return', 'stop'):
                if j > i and lst[j][0] and total[lst[j][0]]: break
                if lst[j][1][0] in JUMP: break
                j += 1
            else:
                if j < len(lst):
                    seg = lst[i:j+1]
                    if any(total[x] for x in labels_in([(None, seg[0][1])] + seg[1:])): continue
                    if any(refs(seg).values()) : continue
                    st = sites(body, l, [])
                    if len(st) != total[l] or any(q is lst and i <= k <= j for q, k in st): continue
                    dead = i > 0 and lst[i-1][1][0] in JUMP and not (len(lst) and False)
                    simple = len(seg) <= 3 and not any(kids(x) for _, x in seg)
                    if not (simple or (len(st) == 1 and dead)): continue
                    import copy
                    rep = [(None, copy.deepcopy(x)) for _, x in seg if x[0] != 'nop']
                    if dead: seglen = j + 1 - i
                    for q, k in sorted(st, key=lambda t: -t[1]):
                        lab = q[k][0]; r = copy.deepcopy(rep)
                        if lab: r.insert(0, (lab, ['nop']))
                        q[k:k+1] = r
                    # the original stays; unreachable code is deleted by the next pass
                    return True
        return False
    return visit(body)
def drop_dead(lst, total):
    ch = False
    for _, s in lst:
        for b in kids(s): ch |= drop_dead(b, total)
    i = 0
    while i < len(lst):
        if lst[i][1][0] in JUMP:
            k = i + 1
            while k < len(lst) and not any(total[x] for x in ([lst[k][0]] if lst[k][0] else [])) and not any(total[x] for x in labels_in([lst[k]])): k += 1
            if k > i + 1: del lst[i+1:k]; ch = True
        i += 1
    return ch
def restructure(body):
    """goto elimination by rewriting until a fixed point"""
    if not body or body[-1][1][0] not in JUMP: body.append((None, ['return']))
    while True:
        total = refs(body)
        if drop_dead(body, total): continue
        if inline_tails(body, total): continue
        break
    changed = True
    while changed:
        total = refs(body); changed = _rs(body, total)
    return body
def _closed(lst, total):
    labs = labels_in(lst)
    if not labs: return True
    r = refs(lst); return all(r[l] == total[l] for l in labs)
def _rs(lst, total):
    for _, s in lst:
        for b in kids(s):
            if _rs(b, total): return True
    # drop unreferenced label-only nops
    for i, (l, s) in enumerate(lst):
        if s[0] == 'nop' and (l is None or total[l] == 0) : del lst[i]; return True
        if l and total[l] == 0: lst[i] = (None, s); return True
    pos = {l: i for i, (l, s) in enumerate(lst) if l}
    for i, (l, s) in enumerate(lst):
        if s[0] == 'goto' and i+1 < len(lst) and lst[i+1][0] == s[1]:
            lst[i] = (l, ['nop']) ; return True
        if s[0] != 'IF': continue
        nxt = lst[i+1][0] if i+1 < len(lst) else None
        brs = [b for _, b in s[1]] + ([s[2]] if s[2] else [])
        for b in brs:           # trailing goto to the statement after the IF
            if b and b[-1][1][0] == 'goto' and b[-1][1][1] == nxt and nxt:
                b[-1] = (b[-1][0], ['nop']); return True
        if len(s[1]) == 1 and not s[2]:
            c, b = s[1][0]
            if len(b) == 1 and b[0][0] is None and b[0][1][0] == 'goto':
                j = pos.get(b[0][1][1])
                if j is not None and j > i+1 and _closed(lst[i+1:j], total):
                    inner = lst[i+1:j]
                    lst[i:j] = [(l, ['IF', [[negate(c), inner]], None])]; return True
        if not s[2] and s[1][-1][1]:
            # IF(..){..goto B}; S2; B:  ->  IF{..}else{S2}
            tg = [b[-1][1][1] if b and b[-1][1][0] == 'goto' else None for _, b in s[1]]
            if tg[0] and all(t == tg[0] for t in tg):
                j = pos.get(tg[0])
                if j is not None and j > i+1 and _closed(lst[i+1:j], total):
                    inner = lst[i+1:j]
                    for _, b in s[1]: b[-1] = (b[-1][0], ['nop'])
                    s[2] = inner; del lst[i+1:j]; return True
    # natural loops
    for i, (l, s) in enumerate(lst):
        if not l or s[0] == 'LOOP' or not total[l]: continue
        js = [j for j in range(i, len(lst)) if refs([lst[j]])[l]]
        if not js: continue
        j = js[-1]; seg = lst[i:j+1]
        if refs(seg)[l] != total[l]: continue
        sub = [(None, s)] + lst[i+1:j+1]
        labs = labels_in(sub); r = refs(sub)
        if any(r[x] != total[x] for x in labs): continue
        if s[0] == 'DO' and False: continue
        lst[i:j+1] = [(None, ['LOOP', l, sub])]; return True
    return False
