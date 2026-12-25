"""C wrappers of the scalar functions, compiled with g++ for the comparison with the Python version."""
import json, sys
M = json.load(open(sys.argv[1] + '/meta.json')); o = ['#include "driver.cpp"', '#include <cstring>', 'extern "C" {']
for m in M:
    if m['kind'] != 's': continue
    k = 0; a = []
    for n, t in m['args']:
        if t == 'c': a.append('std::complex<double>(a[%d], a[%d])' % (k, k + 1)); k += 2
        else: a.append(('(%s)' % {'i': 'int', 'u': 'unsigned'}[t] if t else '') + 'a[%d]' % k); k += 1
    c = 'drv::%s(%s)' % (m['name'], ', '.join(a))
    o.append('int w_%s(const double* a, double* r) { try { %s return 0; } catch (const std::exception& e) { return 1; } }' % (m['name'], 'auto z = %s; r[0] = z.real(); r[1] = z.imag();' % c if m['ret'] == 'C' else 'r[0] = %s;' % c))

# complete problems: all inputs in one array of numbers, user functions as callbacks
o.append("""}
namespace io {
typedef double (*F1)(double); typedef double (*F2)(double, double); typedef double (*FV)(const double*, long); typedef void (*FVV)(const double*, long, double*); typedef void (*FC)(double, double, double*);
struct In { const double* a; void** f; double d() { return *a++; } int i() { return int(*a++); } drv::Cx c() { double x = *a++, y = *a++; return drv::Cx(x, y); }
  drv::Vec v() { long n = long(*a++); drv::Vec r(a, a + n); a += n; return r; } drv::CVec cv() { long n = long(*a++); drv::CVec r; for (long k = 0; k < n; ++k) r.push_back(c()); return r; } drv::Rows m() { long n = long(*a++); drv::Rows r; for (long k = 0; k < n; ++k) r.push_back(v()); return r; }
  void* p() { return f[long(*a++)]; } drv::Fn f1() { auto g = (F1)p(); if (!g) return drv::Fn(); return g; } drv::Fn2 f2() { return (F2)p(); } drv::FnV fv() { auto g = (FV)p(); return [g](const drv::Vec& x) { return g(x.data(), long(x.size())); }; }
  drv::FnVV fvv() { auto g = (FVV)p(); if (!g) return drv::FnVV(); return [g](const drv::Vec& x) { drv::Vec y(x.size()); g(x.data(), long(x.size()), y.data()); return y; }; } drv::FnC fc() { auto g = (FC)p(); return [g](drv::Cx z) { double r[2]; g(z.real(), z.imag(), r); return drv::Cx(r[0], r[1]); }; } };
std::vector<double> R; void put(double x) { R.push_back(x); } void put(int x) { R.push_back(x); } void put(bool x) { R.push_back(x); } void put(drv::Cx z) { R.push_back(z.real()); R.push_back(z.imag()); }
template <class T> void put(const std::vector<T>& v) { R.push_back(double(v.size())); for (auto& x : v) put(x); }
template <class... T> void put(const std::tuple<T...>& t) { std::apply([](auto&... x) { (put(x), ...); }, t); }
std::string msg; }
extern "C" { const char* a_msg() { return io::msg.c_str(); } const double* a_out(long* n) { *n = long(io::R.size()); return io::R.data(); }""")
G = {('s', 'D'): 'd', ('s', 'I'): 'i', ('s', 'C'): 'c', ('a', 'D', 1): 'v', ('a', 'C', 1): 'cv', ('a', 'D', 2): 'm'}
for m in M:
    if m['kind'] == 'dist': n = len(m['args']); o.append('int a_%s(const double* a, void** f) { io::In q{a, f}; io::R.clear(); try { %s io::put(drv::%s(%s)); return 0; } catch (const std::exception& e) { io::msg = e.what(); return 1; } }' % (m['name'], ' '.join('auto x%d = q.%s();' % (k, 'i' if k == n - 1 else 'd') for k in range(n)), m['name'], ', '.join('x%d' % k for k in range(n))))
    if m['kind'] != 'alg': continue
    t = []
    for k, a in enumerate(m['args']):
        g = {'1': 'f1'}.get('') if a['k'] != 'f' else ('fvv' if a['sig']['kind'] == 'S' else 'fv' if a['sig']['args'][0]['k'] == 'a' else 'fc' if a['t'] == 'C' else 'f2' if len(a['sig']['args']) == 2 else 'f1')
        g = g or G[(a['k'], a['t'], a['d']) if a['k'] == 'a' else (a['k'], a['t'])]; t.append('auto x%d = q.%s();' % (k, g))
    o.append('int a_%s(const double* a, void** f) { io::In q{a, f}; io::R.clear(); try { %s io::put(drv::%s(%s)); return 0; } catch (const std::exception& e) { io::msg = e.what(); return 1; } }' % (m['name'], ' '.join(t), m['name'], ', '.join('x%d' % k for k in range(len(m['args'])))))
o.append('}'); open(sys.argv[1] + '/ref.cpp', 'w').write('\n'.join(o) + '\n')
