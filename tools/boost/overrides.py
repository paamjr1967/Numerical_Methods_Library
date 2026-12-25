"""Rules for the C++ standard library and for the few functions that are written by hand.  MIT License."""
import re
M = 'boost::math::'
FUNCS = {M + k: '_' + k for k in 'isnan isinf isfinite isnormal fpclassify signbit copysign changesign'.split()}
FUNCS.update({M + 'sign': '_sign'})
FUNCS.update({M + 'detail::%s_impl' % k: '_' + k for k in 'isnan isinf isfinite isnormal fpclassify signbit copysign changesign'.split()})
CC = 'abs fabs sqrt floor ceil ldexp frexp isinf isnan isfinite isnormal fmod trunc round copysign fpclassify signbit hypot fma ilogb logb scalbn modf fdim fmax fmin'.split()
FUNCS.update({M + 'ccmath::' + k: {'abs': '_fabs', 'fmax': '_fmax', 'fmin': '_fmin'}.get(k, '_' + k) for k in CC})
FUNCS.update({M + 'prime_count': 'prime_count', M + 'prime_sieve': 'prime_sieve', M + 'prime_range': 'prime_range', M + 'detail::has_denorm_now': 'has_denorm_now', M + 'policies::detail::replace_all_in_string': 'nothing',
   M + 'detail::float_distance_by_bits': 'float_distance_by_bits', M + 'tools::detail::threads_available': 'one', M + 'detail::bernoulli_overflow_limit_': 'one'})
FUNCS = {k: ('_own_' + v if not v.startswith('_') else v) for k, v in FUNCS.items()}
STDCLS = {'valarray', 'mersenne_twister_engine', 'uniform_real_distribution', 'normal_distribution', 'cauchy_distribution', 'uniform_int_distribution', 'mutex', 'recursive_mutex', 'random_device', 'basic_stringstream', 'basic_ostringstream', 'discrete_distribution', 'list', 'map', 'unordered_map', 'set', 'priority_queue', 'queue', 'stack', 'chrono', 'thread', 'future', 'optional', 'bitset', 'atomic_flag', 'once_flag', 'lock_guard', 'unique_lock', 'scoped_lock'}
MATH = {'boost::math::optimization::fabs': 'abs', 'fabs': 'abs', 'std::abs': 'abs', 'abs': 'abs', 'std::fabs': 'abs', 'labs': 'abs', 'std::norm': '_cnorm', 'std::conj': '_conj', 'std::arg': '_carg', 'std::real': '_re', 'std::imag': '_im', 'std::polar': '_polar'}
for k in 'sqrt exp log log2 log10 pow sin cos tan asin acos atan atan2 sinh cosh tanh asinh acosh atanh expm1 log1p floor ceil fmod ldexp frexp fma ilogb logb trunc round hypot cbrt copysign erf erfc tgamma lgamma scalbn modf nextafter fmin fmax isnan isinf isfinite signbit isnormal fpclassify rint nearbyint lround llround exp2 fdim remainder'.split(): MATH[k] = '_' + k; MATH['std::' + k] = '_' + k
INLINE = {'std::swap', 'std::max', 'std::min', 'std::tie', 'std::move', 'std::forward', 'std::make_pair', 'std::make_tuple', 'std::get', 'std::isnan', 'std::isinf', 'std::begin', 'std::end', 'std::size', 'std::forward_as_tuple', 'std::as_const', 'std::exchange', 'std::addressof', 'std::ref', 'std::cref'}
EXC = {'std::exception': '_std_exception', 'std::runtime_error': '_runtime_error', 'std::logic_error': '_logic_error', 'std::domain_error': '_domain_error', 'std::overflow_error': '_overflow_error', 'std::underflow_error': '_underflow_error', 'std::invalid_argument': '_invalid_argument', 'std::out_of_range': '_out_of_range', 'std::range_error': '_runtime_error',
   M + 'evaluation_error': '_evaluation_error', M + 'rounding_error': '_rounding_error', 'std::bad_alloc': 'MemoryError', 'std::length_error': '_out_of_range'}
def exc(n): return EXC.get(n, '_std_exception')
def tr(): import __main__; return __main__
def cname(t): return t.get('n', '') if t['k'] == 'c' else ''
def extname(f, unknown):
    e = f['ext']
    if e in MATH: return MATH[e]
    return '_' + re.sub(r'\W', '_', e.replace('std::', '').replace('__builtin_', 'b_').strip('_:'))
def policy_action(pt, kind):
    for p in pt[::-1]:
        t = tr().strip(p)
        for a in t.get('ta', []):
            if isinstance(a, dict):
                u = tr().T(a['t'])
                if cname(u) == M + 'policies::' + kind: return u['ta'][0]
        if cname(t) == M + 'policies::' + kind: return t['ta'][0]
    return {'underflow_error': 2, 'denorm_error': 2, 'indeterminate_result_error': 2}.get(kind, 0)
def binary(c, o, a, b, ta, tb):
    m = tr(); na, nb = cname(ta), cname(tb)
    if na == 'std::complex' or nb == 'std::complex':
        if o == '/': return '_cdiv(%s, %s)' % (a, b)
        return '%s %s %s' % (m.paro(a, o, 0), o, m.paro(b, o, 1))
    if na in m.ITER or nb in m.ITER:
        rv = 'reverse' in na or 'reverse' in nb
        if o == '-' and nb in m.ITER: return '%s[1] - %s[1]' % ((m.par(a), m.par(b)) if not rv else (m.par(b), m.par(a)))
        if na not in m.ITER: a, b = b, a
        return '_padd(%s, %s)' % (a, b if (o == '+') != rv else '-' + m.par(b))
    if na.startswith('std::basic_string') or nb.startswith('std::basic_string'): return "str(%s) + str(%s)" % (a, b)
    return '%s %s %s' % (m.paro(a, o, 0), o, m.paro(b, o, 1))
def std_ctor(c, t, N, a, n):
    m = tr(); io = n[4]; el = lambda k=0: m.T(t['ta'][k]['t'])
    if N in ('std::vector', 'std::deque', 'std::list', 'std::initializer_list'):
        a = [x for x in a if not cname(c.typ(x)).startswith('std::allocator')]
        if not a: return '[]'
        t0 = c.typ(a[0])
        if len(a) == 1:
            if t0['k'] in 'iu': return m.many(m.zero(el()), m.par(c.e(a[0])), el())
            x = c.e(a[0]); return x if a[0][0] in ('init', 'ctor', 'call') else '_cp(%s)' % x
        if t0['k'] == 'p' or cname(t0) in m.ITER: return '_slice(%s, %s)' % (c.e(a[0]), c.e(a[1]))
        v = c.e(a[1]); return m.many(v if m.box(el()) else '_cp(%s)' % v if a[1][0] == 'var' else v, m.par(c.e(a[0])), el())
    if N == 'std::array': return m.zero(t) if not a else '_cp(%s)' % c.e(a[0])
    if N in ('std::pair', 'std::tuple'):
        if not a: return m.zero(t)
        if len(a) == 1 and cname(c.typ(a[0])) in ('std::pair', 'std::tuple'): return 'list(%s)' % c.e(a[0]) if io['lv'] else c.e(a[0])
        A = [x['t'] for x in t['ta'] if isinstance(x, dict)]; r = []
        for x, p in zip(a, A):
            q = m.T(p); r.append(c.ref(x) if q['k'] == 'r' and not q['c'] and m.box(m.T(q['to'])) else c.conv(c.val(x), c.typ(x), m.strip(p)) if c.typ(x)['k'] in 'biuf' and m.strip(p)['k'] in 'biuf' else c.val(x))
        return '[%s]' % ', '.join(r)
    if N == 'std::complex':
        r = [c.e(x) for x in a]
        if not r: return '0j'
        if len(r) == 1: return r[0] if cname(c.typ(a[0])) == 'std::complex' else 'complex(%s)' % r[0]
        return 'complex(%s)' % r[0] if r[1] == '0.0' else 'complex(%s)' % ', '.join(r)
    if N.startswith('std::function'): return c.e(a[0]) if a else 'None'
    if N in m.SMART: return c.deref(a[0]) if a and a[0][0] != 'null' and c.typ(a[0])['k'] == 'p' else 'None' if not a else c.e(a[0])
    if N.startswith(('std::atomic', 'std::__atomic')): return '_Atomic(%s)' % (c.e(a[0]) if a else '0')
    if N in m.ITER:
        if not a: return 'None'
        x = c.e(a[0]); return '_rit(%s)' % x if 'reverse' in N and 'reverse' not in cname(c.typ(a[0])) else x
    if N in EXC: return '%s(%s)' % (EXC[N], c.e(a[0]) if a else '')
    if N.startswith('std::basic_string') and 'stream' not in N: return 'str(%s)' % c.e(a[0]) if a else "''"
    k = N.split('::')[-1]
    if k in ('lock_guard', 'unique_lock', 'scoped_lock', '_Placeholder', 'allocator', 'less', 'greater', 'memory_order'): return 'None' if k not in ('less', 'greater') else '_' + k
    if N.startswith('std::chrono'): return c.e(a[0]) if a else '0.0'
    if k == 'slice': return 'slice(%s, %s + %s*%s, %s)' % (c.e(a[0]), c.e(a[0]), m.par(c.e(a[1])), m.par(c.e(a[2])), c.e(a[2]))
    if k not in STDCLS: m.unknown['ctor ' + N] += 1
    return '_%s(%s)' % (k, ', '.join(v for v in [c.val(x) for x in a] if v != 'None'))
def std_call(c, f, a, n):
    m = tr(); e = f['ext']; g = e.split('::')[-1]
    if a and 'execution' in cname(c.typ(a[0])): a = a[1:]; f = dict(f, pt=f['pt'][1:], dr=f['dr'][1:])
    E = lambda i: c.e(a[i])
    if '::raise_' in e:
        kind = g[6:]; act = policy_action(f['pt'], kind); V = [c.e(x) for x, d, p in zip(a, f['dr'], f['pt']) if not d and not cname(m.strip(p)).startswith(M + 'policies')]
        if act == 2:
            if kind == 'overflow_error': return '_inf'
            if kind in ('domain_error', 'pole_error'): return '_nan'
            if kind == 'indeterminate_result_error': return V[3] if len(V) > 3 else V[-1]
            if kind == 'underflow_error': return '0.0'
            return V[2] if len(V) > 2 else '0.0'
        return '_raise_%s(%s)' % (kind, ', '.join(V))
    if e in MATH:
        t = c.typ(a[0]) if a else {}
        if cname(t) == 'std::complex' or len(a) > 1 and cname(c.typ(a[1])) == 'std::complex':
            if g in ('abs', 'norm', 'conj', 'arg', 'real', 'imag'): return ('abs' if g == 'abs' else MATH[e]) + '(%s)' % E(0)
            return '_c%s(%s)' % (g, ', '.join(c.e(x) for x in a))
        if g in ('frexp', 'modf'): return '%s(%s, %s)' % (MATH[e], E(0), E(1))
        r = '%s(%s)' % (MATH[e], ', '.join(c.e(x) for x in a)); ret = m.T(n[1])
        return '_f32(%s)' % r if ret['k'] == 'f' and ret['w'] == 32 and g not in ('abs', 'fabs', 'floor', 'ceil', 'ldexp') else r
    if e in ('std::max', 'std::min'):
        if len(a) == 1: return '%s(%s)' % (g, E(0))
        if len(a) == 3: return '%s(%s, %s, key=_key(%s))' % (g, E(0), E(1), E(2))
        return '%s(%s, %s)' % (g, E(0), E(1))
    if e in ('std::move', 'std::forward', 'std::as_const', 'std::ref', 'std::cref') and len(a) == 1: return E(0)
    if e == 'std::swap':
        p, q = c.lv(a[0]), c.lv(a[1])
        if m.box(c.typ(a[0])) or p[0] in ('item', 'attr') and q[0] in ('item', 'attr'):
            if p[0] == 'ref' or q[0] == 'ref' or ':=' in str(p) or ':=' in str(q): return '_swapr(%s, %s)' % (c.mkref(p), c.mkref(q))
            x, y = c.read(p), c.read(q); return '%s, %s = %s, %s' % (x, y, y, x)
        return '_swap(%s, %s)' % (c.read(p), c.read(q))
    if e in ('std::make_pair', 'std::make_tuple'): return '[%s]' % ', '.join(c.cpv(x) for x in a)
    if e in ('std::tie', 'std::forward_as_tuple'): return '[%s]' % ', '.join(c.ref(x) if m.box(c.typ(x)) and x[0] in ('var', 'mem', 'idx', 'un', 'opcall') else c.val(x) for x in a)
    if e == 'std::get': return c.read(c.lv(n))
    if e in ('std::begin', 'std::cbegin'): return '(%s, 0)' % E(0)
    if e in ('std::end', 'std::cend'): x = E(0); return '(%s, len(%s))' % (x, x)
    if e == 'std::size': return 'len(%s)' % E(0)
    if e in ('std::make_shared', 'std::make_unique', 'std::allocate_shared'):
        t = m.T(n[1]); q = m.T(t['ta'][0]['t']); return make(c, q, a)
    if g == '_mm_getcsr': return '0'
    if e in ('__assert_fail', '__builtin_expect'): return E(0) if g == '__builtin_expect' else 'None'
    if e in ('memcpy', 'std::memcpy'): return '_memcpy(%s, %s, %s, %r, %r)' % (E(0), E(1), E(2), ptr_t(c, a[0]), ptr_t(c, a[1]))
    if e == 'std::distance': return '%s[1] - %s[1]' % (m.par(E(1)), m.par(E(0)))
    if e in ('std::next', 'std::prev'): return '_padd(%s, %s%s)' % (E(0), '-' if e == 'std::prev' else '', m.par(E(1)) if len(a) > 1 else '1')
    if e == 'std::advance': l = c.lv(a[0]); return c.store(l, '_padd(%s, %s)' % (c.read(l), E(1)))
    if e.startswith('std::operator') or e.startswith('__gnu_cxx::operator'):
        o = f.get('op'); 
        if len(a) == 2: return binop(c, o, a)
    if e == 'std::numeric_limits' : return '0'
    if g in ('real', 'imag', 'conj', 'norm', 'arg', 'polar', 'exp', 'log', 'sqrt', 'sin', 'cos', 'sinh', 'cosh', 'tan', 'tanh', 'pow') and False: pass
    nm = extname(f, None); r = []
    for x, p in zip(a, f['pt']):
        p = m.T(p); r.append(c.ref(x) if p['k'] == 'r' and not p['c'] and not p.get('rv') and m.box(m.T(p['to'])) else c.arg(x, p))
    r += [c.val(x) for x in a[len(f['pt']):]]
    m.unknown['call ' + e + ' ' + nm] += 1; return '%s(%s)' % (nm, ', '.join(r))
def ptr_t(c, x):
    m = tr()
    while x[0] == 'cast': 
        if m.T(x[4])['k'] == 'a': return m.T(m.T(x[4])['to'])['s']
        x = x[3]
    t = c.typ(x); return m.T(t['to'])['s'] if t['k'] == 'p' else '?'
def make(c, q, a):
    """std::make_shared<Q>(args): the constructor is chosen by the number and the kind of the arguments"""
    m = tr()
    if not q.get('ours'): return std_ctor(c, q, cname(q), a, ['ctor', 0, None, a, {'lv': True}])
    L = m.ctors[q['id']]; seen = []; best = None
    A = [x for x in a]
    for o in L:
        if o['id'] in seen: continue
        seen.append(o['id']); P = o['p']
        if len(P) < len(A): continue
        s = 0
        for x, p in zip(A, P):
            tx, tp = c.typ(x), m.strip(p['t'])
            if tx is tp or tx == tp: s += 3
            elif tx['k'] in 'biuf' and tp['k'] in 'biuf': s += 1
            elif p['drop']: s += 1
            elif tx['k'] == tp['k'] and cname(tx) == cname(tp): s += 1
            else: s -= 50
        s -= len(P) - len(A)
        if best is None or s > best[0]: best = (s, o)
    if best is None:
        if not a: return '\x01c%d\x02()' % q['id']
        m.notes['make_shared ' + q['n']] += 1; return '_unsupported(%r)' % q['n']
    o = best[1]; r = [c.arg(x, m.T(p['t'])) for x, p in zip(A, o['p']) if not p['drop']]
    if len(o['p']) > len(A): m.notes['default args in make_shared ' + q['n']] += 1
    return '\x01k%d\x02(%s)' % (o['id'], ', '.join(r))
def binop(c, o, a):
    m = tr(); ta, tb = c.typ(a[0]), c.typ(a[1]); x, y = c.e(a[0]), c.e(a[1])
    if o in ('==', '!='):
        if cname(ta) in m.ITER: return '%s[1] %s %s[1]' % (m.par(x), o, m.par(y))
        if y == 'None' or x == 'None': return '%s %s None' % (m.par(x if y == 'None' else y), 'is' if o == '==' else 'is not')
        return '%s %s %s' % (m.paro(x, o, 0), o, m.paro(y, o, 1))
    if o in ('<', '>', '<=', '>='):
        if cname(ta) in m.ITER: return '%s[1] %s %s[1]' % (m.par(x), o, m.par(y))
        return '%s %s %s' % (m.paro(x, o, 0), o, m.paro(y, o, 1))
    if o == '<<': return '_out(%s, %s)' % (x, y)
    if o == '&' or o == '|': return '%s %s %s' % (m.par(x), o, m.par(y))
    return binary(c, o, x, y, ta, tb)
def std_op(c, f, n):
    o = n[2]; a = n[4]; m = tr(); t = c.typ(a[0]); N = cname(t)
    if o in ('[]', '*') and len(a) + (o == '*') == 2: return c.read(c.lv(n))
    if o == '()':
        if N.startswith('std::function'): return '%s(%s)' % (m.par(c.e(a[0])), ', '.join(c.val(x) for x in a[1:]))
        return '%s(%s)' % (m.par(c.e(a[0])), ', '.join(c.ref(x) if m.T(p)['k'] == 'r' and not m.T(p)['c'] and not m.T(p).get('rv') and m.box(m.strip(p)) else c.val(x) for x, p in zip(a[1:], f['pt'])))
    if o in ('++', '--'):
        if N.startswith(('std::atomic', 'std::__atomic')): return '%s.add(%s)' % (m.par(c.e(a[0])), '1' if o == '++' else '-1')
        return c.iterinc(n)
    if o in ('=', '+=', '-=', '*=', '/='): 
        s = std_asg(c, f, n); c.pre.append(s); return c.read(c.lv(a[0]))
    if o == '->': return c.e(a[0])
    if len(a) == 1:
        if o == '-': return '-' + m.par(c.e(a[0]))
        if o == '!': return 'not ' + m.par(c.e(a[0]))
        if o == '+': return c.e(a[0])
    if len(a) == 2: return binop(c, o, a)
    m.unknown['op %s %s' % (o, N)] += 1; return 'None'
def std_asg(c, f, n):
    o = n[2]; a = n[4]; m = tr(); t = c.typ(a[0]); N = cname(t)
    if N.startswith(('std::atomic', 'std::__atomic')): x = m.par(c.e(a[0])); return '%s.store(%s)' % (x, c.e(a[1])) if o == '=' else '%s.add(%s%s)' % (x, '-' if o == '-=' else '', m.par(c.e(a[1])))
    L = a[0]
    if L[0] == 'call' and L[2].get('ext') == 'std::tie' and o == '=':
        ls = [c.lv(x) for x in L[3]]; v = c.e(a[1])
        if all(l[0] != 'ref' and ':=' not in str(l) and l[0] != 'val' for l in ls): return ', '.join(c.read(l) for l in ls) + ' = ' + v
        q = c.t_(); return '\n'.join(['%s = %s' % (q, v)] + [c.store(l, '%s[%d]' % (q, i)) for i, l in enumerate(ls) if l[0] != 'val'])
    if N.startswith('std::basic_string') and o == '+=': l = c.lv(a[0]); return c.store(l, '%s + str(%s)' % (c.read(l), c.e(a[1])))
    return c.opcall_asg(n)
def std_method(c, f, n):
    m = tr(); g = f['n']; a = n[4]; o = n[3]; t = c.typ(o) if not n[5] else m.strip_ptr(c.typ(o)); N = cname(t); X = lambda: m.par(c.deref(o) if n[5] else c.e(o)); E = lambda i: c.e(a[i])
    if g.startswith('operator'):
        if N.startswith(('std::atomic', 'std::__atomic')): return X() + '.v'
        if g == 'operator bool' : return '%s is not None' % X()
        if N == 'std::integral_constant': return str(t['ta'][1]) if t['ta'][1] not in (0, 1) else ('False', 'True')[t['ta'][1]]
        op = f.get('op')
        if op: return std_op(c, f, ['opcall', n[1], op, f, [o] + a, False])
    if N.startswith(('std::atomic', 'std::__atomic')): return '%s.%s(%s)' % (X(), g, ', '.join(c.e(x) for x in a[:1 if g in ('store', 'fetch_add', 'fetch_sub', 'exchange') else 0]))
    if N == 'std::complex':
        if g in ('real', 'imag'):
            if not a: return '%s.%s' % (X(), g)
            l = c.lv(o); z = c.read(l); return c.store(l, 'complex(%s, %s.imag)' % (E(0), z) if g == 'real' else 'complex(%s.real, %s)' % (z, E(0)))
    if N.startswith('std::basic_string') and 'stream' not in N: return X() if g in ('c_str', 'data') else 'len(%s)' % X() if g in ('size', 'length') else '_str_%s(%s)' % (g, ', '.join([X()] + [c.e(x) for x in a]))
    if N in m.SMART:
        if g == 'get': return '([%s], 0)' % X()
        if g == 'reset': return c.store(c.lv(o), c.deref(a[0]) if a else 'None')
    if N in ('std::vector', 'std::array', 'std::deque', 'std::list', 'std::initializer_list'):
        x = X()
        if g in ('size', 'max_size', 'capacity'): return 'len(%s)' % x
        if g == 'empty': return 'not %s' % x
        if g in ('begin', 'cbegin', 'data'): return '(%s, 0)' % x
        if g in ('end', 'cend'): return '(%s, len(%s))' % (x, x)
        if g in ('rbegin', 'crbegin'): return '(%s, len(%s) - 1)' % (x, x)
        if g in ('rend', 'crend'): return '(%s, -1)' % x
        if g in ('push_back',): return '%s.append(%s)' % (x, c.cpv(a[0]))
        if g == 'emplace_back':
            q = m.T(t['ta'][0]['t'])
            if m.box(q) or len(a) == 1 and c.typ(a[0]) == q: return '%s.append(%s)' % (x, c.cpv(a[0]))
            return '%s.append(%s)' % (x, make(c, q, a) if q.get('ours') else std_ctor(c, q, cname(q), a, ['ctor', 0, None, a, {'lv': True}]))
        if g in ('back', 'front', 'at', 'operator[]'): return c.read(c.lv(n))
        if g == 'reserve' or g == 'shrink_to_fit': return 'None'
        if g == 'clear': return '%s.clear()' % x
        if g == 'pop_back': return '%s.pop()' % x
        if g == 'pop_front': return '%s.pop(0)' % x
        if g == 'push_front': return '%s.insert(0, %s)' % (x, c.val(a[0]))
        if g == 'fill': return '_fillall(%s, %s)' % (x, c.val(a[0]))
        if g == 'swap': return '_swap(%s, %s)' % (x, E(0))
        if g == 'resize':
            q = m.T(t['ta'][0]['t']); z = c.val(a[1]) if len(a) > 1 else m.zero(q); return '_resize(%s, %s, lambda: %s)' % (x, E(0), z)
        if g == 'assign':
            q = m.T(t['ta'][0]['t'])
            if len(a) == 2 and (c.typ(a[0])['k'] == 'p' or cname(c.typ(a[0])) in m.ITER): return '%s[:] = _slice(%s, %s)' % (x, E(0), E(1))
            return '%s[:] = %s' % (x, m.many(c.val(a[1]), m.par(E(0)), q) if len(a) == 2 else E(0))
        if g in ('insert', 'erase'): return '_%s(%s, %s)' % (g, x, ', '.join(c.val(y) for y in a))
        if g == 'get_allocator': return 'None'
    if N in m.ITER and g == 'base': return '_padd(%s, 1)' % X() if 'reverse' in N else X()
    if N.startswith('std::chrono') and g == 'count': return X()
    if g == 'allocate': return '([0.0]*%s, 0)' % m.par(E(0))
    if g == 'deallocate': return 'None'
    if N in EXC or g == 'what': return 'str(%s)' % X()
    if N == 'std::type_info': return X()
    m.unknown['method %s::%s' % (N, g)] += 1
    return '%s.%s(%s)' % (X(), g if g not in m.BUILT else g + '_', ', '.join(c.val(x) for x in a))
