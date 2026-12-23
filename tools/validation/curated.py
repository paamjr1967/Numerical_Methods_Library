"""examples whose functions are typed as text"""
import sys, math, json
sys.path.insert(0, '../../src'); from nmlib import engine as E
C = E.CATALOG; X = {}
def ds(n, **v):
    X[n] = v; s = n[1:]
    if s not in C or not C[s]['args']: s = 's' + n[1:]
    if s in C:
        m = {}; a, b = C[n]['args'], C[s]['args']
        if len(a) == len(b):
            nm = {x['n']: y['n'] for x, y in zip(a, b)}; X[s] = {nm[k]: q for k, q in v.items()}
col = lambda x: [[q] for q in x]
q = dict(EPSABS=0, EPSREL=1e-4)
ds('dqags', F='log(x)/sqrt(x)', A=0, B=1, **q, LIMIT=100, LENW=400); ds('dqagse', F='log(x)/sqrt(x)', A=0, B=1, **q, LIMIT=100)
ds('dqag', F='2/(2+sin(31.4159*x))', A=0, B=1, **q, KEY=6, LIMIT=100, LENW=400); ds('dqage', F='2/(2+sin(31.4159*x))', A=0, B=1, **q, KEY=6, LIMIT=100)
ds('dqagi', F='sqrt(x)*log(x)/(x+1)^2', BOUND=0, INF=1, **q, LIMIT=100, LENW=400); ds('dqagie', F='exp(-x^2)', BOUND=0, INF=2, **q, LIMIT=100)
P = [[1/7], [2/3], [0], [0]]; ds('dqagp', F='1/sqrt(abs(x-1/7)) + 1/sqrt(abs(x-2/3))', A=0, B=1, NPTS2=4, POINTS=P, **q, LENIW=204, LENW=404); ds('dqagpe', F='1/sqrt(abs(x-1/7)) + 1/sqrt(abs(x-2/3))', A=0, B=1, NPTS2=4, POINTS=P, **q, LIMIT=100)
ds('dqawc', F='1/(x^2+0.01)', A=-1, B=1, C=0.5, **q, LIMIT=100, LENW=400); ds('dqawce', F='1/(x^2+0.01)', A=-1, B=1, C=0.5, **q, LIMIT=100)
ds('dqawf', F='exp(-x/2)', A=0, OMEGA=2, INTEGR=1, EPSABS=1e-4, LIMLST=50, LENIW=450, MAXP1=21, LENW=1425); ds('dqawfe', F='exp(-x/2)', A=0, OMEGA=2, INTEGR=1, EPSABS=1e-4, LIMLST=50, LIMIT=100, MAXP1=21)
ds('dqawo', F='log(x)', A=1e-9, B=1, OMEGA=31.41592653589793, INTEGR=2, **q, LENIW=200, MAXP1=21, LENW=925); ds('dqawoe', F='exp(x)', A=0, B=1, OMEGA=10, INTEGR=1, **q, LIMIT=100, ICALL=1, MAXP1=21)
ds('dqaws', F='1/(1+x)', A=0, B=1, ALFA=-0.5, BETA=-0.5, INTEGR=1, **q, LIMIT=100, LENW=400); ds('dqawse', F='1/(1+x)', A=0, B=1, ALFA=-0.5, BETA=-0.5, INTEGR=1, **q, LIMIT=100)
ds('dqc25c', F='exp(x)', A=-1, B=1, C=0.3, KRUL=0); ds('dqc25f', F='exp(x)', A=0, B=1, OMEGA=10, INTEGR=1, NRMOM=0, MAXP1=21, KSAVE=0)
ds('dqng', F='exp(x)/(x^2+1)', A=0, B=1, **q); ds('dqnc79', FUN='sqrt(x)*sin(x)', A=0, B=2, ERR=1e-8); ds('dgaus8', FUN='exp(-x^2)', A=0, B=2, ERR=1e-10)
for k in (15, 21, 31, 41, 51, 61): ds('dqk%d' % k, F='exp(-x^2)', A=0, B=1)
ds('dqk15i', F='exp(-x)', BOUN=0, INF=1, A=0, B=1); ds('dqk15w', F='cos(x)', W='x^2', A=0, B=1, P1=0, P2=0, P3=0, P4=0, KP=0)
ds('dfzero', F='x^3 - 2x - 5', B=2, C=3, R=2.1, RE=1e-10, AE=1e-10)
ds('dnsqe', FCN='fvec[1] = x[1]^2 + x[2]^2 - 4\nfvec[2] = x[1]*x[2] - 1', IOPT=2, N=2, X=[[2], [0.3]], FVEC=[[0], [0]], TOL=1e-10, NPRINT=0, LWA=60)
ds('dnsq', FCN='for k in range(1, n+1):\n    fvec[k] = (3 - 2*x[k])*x[k] + 1\n    if k > 1:\n        fvec[k] = fvec[k] - x[k-1]\n    if k < n:\n        fvec[k] = fvec[k] - 2*x[k+1]', IOPT=2, N=5, X=[[-1]]*5, LDFJAC=5, XTOL=1e-10, MAXFEV=2000, ML=1, MU=1, EPSFCN=0, DIAG=[[1]]*5, MODE=2, FACTOR=100, NPRINT=0, LR=15)
ds('dsos', FNC='if k == 1:\n    f = x[1]^2 + x[2]^2 - 4\nelse:\n    f = x[1]*x[2] - 1\nf', NEQ=2, X=[[2], [0.3]], RTOLX=1e-8, ATOLX=1e-8, TOLF=1e-8, IFLAG=0, LRW=60, LIW=10)
fit = 't = m\nfor i in range(1, m+1):\n    u = i\n    v = 16 - i\n    w = min(u, v)\n    fvec[i] = %s - (x[1] + u/(v*x[2] + w*x[3]))'
Y = [0.14, 0.18, 0.22, 0.25, 0.29, 0.32, 0.35, 0.39, 0.37, 0.58, 0.73, 0.96, 1.34, 2.1, 4.39]
fc = 'for i in range(1, m+1):\n    t = i - 1\n    fvec[i] = x[1]*exp(-x[2]*t) + x[3] - (3*exp(-0.5*t) + 1)'
ds('dnls1e', FCN=fc, IOPT=1, M=8, N=3, X=[[1], [1], [0]], TOL=1e-10, NPRINT=0, LWA=100)
ds('dnls1', FCN=fc, IOPT=1, M=8, N=3, X=[[1], [1], [0]], LDFJAC=8, FTOL=1e-10, XTOL=1e-10, GTOL=0, MAXFEV=500, EPSFCN=0, DIAG=[[1]]*3, MODE=1, FACTOR=100, NPRINT=0)
ds('dcov', FCN=fc, IOPT=1, M=8, N=3, X=[[3.01], [0.5], [1]], FVEC=[[0]]*8, LDR=8)
F1 = 'ydot[1] = y[2]\nydot[2] = 5*(1 - y[1]^2)*y[2] - y[1]'
for p in 'ds':
    X[p + 'driv1'] = dict(N=2, T=0, Y=[[2], [0]], F=F1, TOUT=5, MSTATE=1, EPS=1e-6, LENW=400)
    X[p + 'driv2'] = dict(N=2, T=0, Y=[[2], [0]], F=F1, TOUT=5, MSTATE=1, NROOT=0, EPS=1e-6, EWT=1e-3, MINT=3, LENW=600, LENIW=80)
    X[p + 'driv3'] = dict(N=2, T=0, Y=[[2], [0]], F=F1, NSTATE=1, TOUT=5, NTASK=1, NROOT=0, EPS=1e-6, EWT=[[1e-3]], IERROR=3, MINT=2, MITER=2, IMPL=0, ML=0, MU=0, MXORD=5, HMAX=5, LENW=600, LENIW=80, NDE=2, MXSTEP=2000)
    X['cdriv1'] = dict(N=1, T=0, Y=[['1+0i']], F='ydot[1] = complex(0, 1)*y[1]', TOUT=3.141592653589793, MSTATE=1, EPS=1e-6, LENW=400)
X['cdriv2'] = {**X['ddriv2'], 'N': 1, 'Y': [['1+0i']], 'F': 'ydot[1] = complex(0, 1)*y[1]', 'TOUT': 3.141592653589793}
X['cdriv3'] = {**X['ddriv3'], 'N': 1, 'NDE': 1, 'Y': [['1+0i']], 'F': 'ydot[1] = complex(0, 1)*y[1]', 'TOUT': 3.141592653589793}
O = 'uprime[1] = u[2]\nuprime[2] = -u[1]'
o = dict(NEQ=2, T=0, Y=[[0], [1]], TOUT=1.5707963267948966, INFO=[[0]]*15, RTOL=[[1e-8]], ATOL=[[1e-8]], LRW=600, LIW=80)
ds('ddeabm', DF=O, **o); ds('dderkf', DF=O, **o); ds('ddebdf', DF='uprime[1] = -0.04*u[1] + 1e4*u[2]*u[3]\nuprime[3] = 3e7*u[2]^2\nuprime[2] = -uprime[1] - uprime[3]', **{**o, 'NEQ': 3, 'Y': [[1], [0], [0]], 'TOUT': 40, 'RTOL': [[1e-6]], 'ATOL': [[1e-10]]})
ds('ddassl', RES='delta[1] = yprime[1] + 10*y[1]\ndelta[2] = y[1] + y[2] - 1', NEQ=2, T=0, Y=[[1], [0]], YPRIME=[[-10], [10]], TOUT=0.2, INFO=[[0]]*15, RTOL=[[1e-6]], ATOL=[[1e-8]], LRW=200, LIW=60)
X['splp'] = None; del X['splp']
tr = dict(N=3, B=[[2], [4], [10]], X=[[0]]*3, NELT=5, IA=[[1], [2], [2], [3], [3]], JA=[[1], [1], [2], [2], [3]], A=[[4], [-1], [4], [-1], [4]], ISYM=1)
fu = dict(N=3, B=[[2], [4], [10]], X=[[0]]*3, NELT=7, IA=[[1], [2], [1], [2], [3], [2], [3]], JA=[[1], [1], [2], [2], [2], [3], [3]], A=[[4], [-1], [-1], [4], [-1], [-1], [4]], ISYM=0)
it = dict(ITOL=1, TOL=1e-8, ITMAX=50, IUNIT=0)
for p in 'ds':
    for n in 'sdcg siccg'.split(): X[p + n] = dict(**tr, **it, LENW=500, LENIW=200)
    for n in 'sdbcg slubc sdcgs slucs sgs silur sjac sdcgn slucn'.split():
        X[p + n] = dict(**(fu), **it, LENW=500, LENIW=200)
    X[p + 'sgs'] = dict(**fu, **it, LENW=500, LENIW=200)
    X[p + 'sdomn'] = X[p + 'sluom'] = dict(**fu, NSAVE=2, **it, LENW=800, LENIW=300)
    X[p + 'sdgmr'] = X[p + 'slugm'] = dict(**fu, NSAVE=3, ITOL=0, TOL=1e-8, ITMAX=50, IUNIT=0, LENW=800, LENIW=300)
    ct = {**tr, 'JA': [[1], [3], [5], [6]]}; cf = {**fu, 'IA': [[1], [2], [2], [1], [3], [3], [2]], 'JA': [[1], [3], [6], [8]], 'A': [[4], [-1], [4], [-1], [-1], [4], [-1]]}
    M = {'MATVEC': '@%ssmv' % p, 'MSOLVE': '@%ssdi' % p}; W = dict(RWORK=[[0.25]]*3, IWORK=[[0], [0], [0], [1]])
    X[p + 'cg'] = dict(**ct, **M, **it, **W); X[p + 'cgs'] = X[p + 'ir'] = dict(**cf, **M, **it, **W); X[p + 'omn'] = dict(**cf, **M, NSAVE=2, **it, **W)
    X[p + 'cgn'] = dict(**cf, **M, MTTVEC='@%ssmtv' % p, **it, **W); X[p + 'bcg'] = dict(**cf, **M, MTTVEC='@%ssmtv' % p, MTSOLV='@%ssdi' % p, **it, **W)
    X[p + 'gmres'] = dict(**cf, **M, ITOL=0, TOL=1e-8, ITMAX=10, IUNIT=0, SB=[[1]]*3, SX=[[1]]*3, LRGW=400, IGWK=[[3], [3], [0], [0], [10]], LIGW=20, **W)
    X[p + 's2lt'] = {k: cf[k] for k in ('N', 'NELT', 'IA', 'JA', 'A', 'ISYM')}; X[p + 'sdscl'] = {**X[p + 's2lt'], 'X': [[1]]*3, 'B': cf['B'], 'JOB': 1, 'ITOL': 1}
    lt = dict(N=3, B=fu['B'], NELT=5, IA=[[1], [2], [2], [3], [3]], JA=[[1], [1], [2], [2], [3]], A=[[4], [-1], [4], [-1], [4]], ISYM=0)
    X[p + 'sli'] = {**lt, 'NELT': 5, 'RWORK': [[4], [-1], [4], [-1], [4]], 'IWORK': None}; del X[p + 'sli']
R9 = range(9); u = lambda x, y: (x*x+y*y)
z = [[0]]*9
X['sepeli'] = dict(INTL=0, IORDER=2, A=0, B=1, M=8, MBDCND=1, BDA=z, ALPHA=0, BDB=z, BETA=0, C=0, D=1, N=8, NBDCND=1, BDC=z, GAMA=0, BDD=z, XNU=0, COFX='af = 1\nbf = 0\ncf = 0', COFY='df = 1\nef = 0\nff = 0', GRHS=[[4]*9]*9, USOL=[[u(i/8, j/8) if i in (0, 8) or j in (0, 8) else 0 for j in R9] for i in R9], IDMN=9, W=[[600]])
X['sepx4'] = {k: v for k, v in X['sepeli'].items() if k not in ('INTL', 'GAMA', 'XNU', 'COFY')}
def coef(n, a):
    s = [q for q in C[n]['args'] if q['n'] == a][0]['sig']['args']; return '\n'.join('%s = %d' % (q['n'].lower(), v) for q, v in zip(s[1:], (1, 0, 0)))
X['sepeli']['COFX'] = coef('sepeli', 'COFX'); X['sepeli']['COFY'] = coef('sepeli', 'COFY'); X['sepx4']['COFX'] = coef('sepx4', 'COFX')
sp = lambda i, j, k: round(-3*math.pi**2*math.sin(math.pi*i)*math.sin(math.pi*j)*math.sin(math.pi*k), 8)
X['hw3crt'] = dict(XS=0, XF=1, L=5, LBDCND=1, BDXS=[[0]*6]*6, BDXF=[[0]*6]*6, YS=0, YF=1, M=5, MBDCND=1, BDYS=[[0]*6]*6, BDYF=[[0]*6]*6, ZS=0, ZF=1, N=5, NBDCND=1, BDZS=[[0]*6]*6, BDZF=[[0]*6]*6, ELMBDA=0, LDIMF=6, MDIMF=6, F=[[sp(i/5, j/5, k/5) for k in range(6) for j in range(6)] for i in range(6)])
X['pois3d'] = dict(LPEROD=1, L=4, C1=1, MPEROD=1, M=4, C2=1, NPEROD=1, N=4, A=[[0], [1], [1], [1]], B=[[-2]]*4, C=[[1], [1], [1], [0]], LDIMF=4, MDIMF=4, F=[[1 if (i, j, k) == (1, 1, 1) else 0 for k in range(4) for j in range(4)] for i in range(4)])
for n, v in X.items():
    single = not any(a['t'] == 'D' for a in C[n]['args']) 
    if single:
        for k in ('TOL', 'RTOL', 'ATOL', 'XTOL', 'FTOL', 'RTOLX', 'ATOLX', 'TOLF', 'EPS', 'RE', 'AE', 'ERR'):
            if k in v:
                lo = 1e-4 if k in ('TOL', 'RTOL', 'XTOL', 'FTOL', 'ATOLX', 'RTOLX', 'TOLF') else 1e-5
                v[k] = [[max(q[0], lo)] for q in v[k]] if isinstance(v[k], list) else max(v[k], lo)
if __name__ == '__main__':
    ok = 0; bad = []
    for n, v in X.items():
        v = {k: q for k, q in v.items() if any(a['n'] == k for a in C[n]['args'])}; X[n] = v
        try:
            o = E.call(n, v); ok += 1
            fl = [(x['n'], x['v']) for x in o['outputs'] if x['k'] == 's' and x['n'] in ('IERR', 'IER', 'IFLAG', 'INFO', 'IERROR', 'IERFLG', 'IDID')]
            if any(q != 0 for _, q in fl) or o['messages']: print(n, fl, o['messages'][:3])
        except Exception as e: bad.append((n, type(e).__name__, str(e)[:160]))
    print(ok, 'ok'); print(*bad, sep='\n')
    json.dump(X, open('curated_examples.json', 'w'))
