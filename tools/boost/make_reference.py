"""Writes tests/boost_reference.json from the results of compare.py and compare_forms.py.  MIT License.
usage: make_reference.py work ref.json algref.json tests/boost_reference.json"""
import ctypes as ct, json, os, sys
W, S, A, OUT = sys.argv[1:5]; L = ct.CDLL(os.path.join(os.path.abspath(W), 'libref.so')); L.a_out.restype = ct.POINTER(ct.c_double); D = ct.c_double
M = {m['name']: m for m in json.load(open(W + '/meta.json'))}; F = {}
def enc(v): return [enc(x) for x in v] if isinstance(v, list) else ('nan' if v != v else v.hex()) if isinstance(v, float) else v
for k, rows in json.load(open(A)).items():
    F[k] = []
    for a, want in rows[:7]:
        if k == 'boost_minimum_global' and a[4] == 2: continue        # equal costs may be sorted in another order
        if M[k]['kind'] == 'dist':                                    # a short table is enough
            a = a[:-1] + [12]; c = [float(x) for x in a]; s = getattr(L, 'a_' + k)((D*len(c))(*c), (ct.c_void_p*20)()); n = ct.c_long(); r = L.a_out(ct.byref(n)); want = None if s else r[:n.value]
        F[k].append([enc(a), enc(want)])
# long double is used inside these C++ functions
TOL = {'boost_wavelet_transform': 1e-11, 'boost_derivative_smoothing': 1e-11, 'boost_daubechies': 1e-10, 'boost_daubechies_filters': 1e-10}
json.dump({'scalar': {k: [[enc(a), w] for a, w in r] for k, r in json.load(open(S)).items()}, 'forms': F, 'tolerance': TOL}, open(OUT, 'w'), separators=(',', ':'))
