"""hand-written cases for families not covered by the original checks; every one is also an example"""
import json, math, sys
sys.path.insert(0, '../../src'); from nmlib import engine as E
CASES = {}
def run(n, v):
    o = E.call(n, v); return {x['n']: ([r[0] for r in x['v']] if x['k'] == 'a' else x['v']) for x in o['outputs']}
def add(n, **v): CASES[n] = v; return v
def both(n, **v):
    add('d' + n, **v); add('s' + n, **v); return run('d' + n, v)
col = lambda x: [[q] for q in x]
G = [[4, -2, 1], [3, 6, -4], [2, 1, 8]]; SP = [[4, 1, 0.5], [1, 5, 2], [0.5, 2, 6]]; IN = [[1, 2, 3], [2, -4, 1], [3, 1, 2]]; b = [[12], [-25], [32]]
up = lambda A: [A[i][j] for j in range(len(A)) for i in range(j+1)]
pack = up
# ---- LINPACK real
f = run('dgefa', dict(A=G, LDA=3, N=3)); both('gedi', A=f['A'], LDA=3, N=3, IPVT=col(f['IPVT']), JOB=11)
B = [[0, 0, 0, 0], [0, -1, -1, -1], [4, 4, 4, 4], [-1, -1, -1, 0]]; v = dict(ABD=B, LDA=4, N=4, ML=1, MU=1)
both('gbco', **v); f = run('dgbfa', v); both('gbdi', ABD=f['ABD'], LDA=4, N=4, ML=1, MU=1, IPVT=col(f['IPVT']))
ABE = [[0, 4, -1, 0], [-1, 4, -1, 0], [-1, 4, -1, 0], [-1, 4, 0, 0]]
f = run('dnbfa', dict(ABE=ABE, LDA=4, N=4, ML=1, MU=1)); both('nbdi', ABE=f['ABE'], LDA=4, N=4, ML=1, MU=1, IPVT=col(f['IPVT']))
PB = [[0, -1, -1, -1], [4, 4, 4, 4]]; v = dict(ABD=PB, LDA=2, N=4, M=1); both('pbco', **v); f = both('pbfa', **v)
both('pbsl', ABD=f['ABD'], LDA=2, N=4, M=1, B=[[1], [2], [3], [4]]); both('pbdi', ABD=f['ABD'], LDA=2, N=4, M=1)
f = run('dpofa', dict(A=SP, LDA=3, N=3)); both('podi', A=f['A'], LDA=3, N=3, JOB=11)
v = dict(AP=col(pack(SP)), N=3); both('ppco', **v); f = both('ppfa', **v); both('ppsl', AP=col(f['AP']), N=3, B=b); both('ppdi', AP=col(f['AP']), N=3, JOB=11)
both('ptsl', N=4, D=[[4]]*4, E=[[-1]]*3, B=[[1], [2], [3], [4]])
v = dict(A=IN, LDA=3, N=3); both('sico', **v); f = both('sifa', **v); both('sisl', A=f['A'], LDA=3, N=3, KPVT=col(f['KPVT']), B=b); both('sidi', A=f['A'], LDA=3, N=3, KPVT=col(f['KPVT']), JOB=111)
v = dict(AP=col(pack(IN)), N=3); both('spco', **v); f = both('spfa', **v); both('spsl', AP=col(f['AP']), N=3, KPVT=col(f['KPVT']), B=b); both('spdi', AP=col(f['AP']), N=3, KPVT=col(f['KPVT']), JOB=111)
T = [[2, 1, -1], [0, 3, 2], [0, 0, 4]]; both('trco', T=T, LDT=3, N=3, JOB=1); both('trdi', T=T, LDT=3, N=3, JOB=111); both('trsl', T=T, LDT=3, N=3, B=b, JOB=1)
X = [[1, 1, 1], [1, 2, 4], [1, 3, 9], [1, 4, 16]]; f = both('qrdc', X=X, LDX=4, N=4, P=3, JPVT=[[0]]*3, JOB=0)
both('qrsl', X=f['X'], LDX=4, N=4, K=3, QRAUX=col(f['QRAUX']), Y=[[6], [5], [7], [10]], JOB=111)
both('svdc', X=X, LDX=4, N=4, P=3, LDU=4, LDV=3, JOB=11)
f = both('chdc', A=SP, LDA=3, P=3, JPVT=[[0]]*3, JOB=0); R = [[f['A'][i][j] if j >= i else 0 for j in range(3)] for i in range(3)]
Z = [[1], [2], [3]]; f = both('chud', R=R, LDR=3, P=3, X=[[1], [0.5], [2]], Z=Z, LDZ=3, NZ=1, Y=[[2]], RHO=[[1]])
both('chdd', R=f['R'], LDR=3, P=3, X=[[1], [0.5], [2]], Z=f['Z'], LDZ=3, NZ=1, Y=[[2]], RHO=col(f['RHO']))
both('chex', R=R, LDR=3, P=3, K=1, L=3, Z=Z, LDZ=3, NZ=1, JOB=1)
add('cchud', R=R, LDR=3, P=3, X=[['1+1i'], ['0.5'], ['2-1i']], Z=Z, LDZ=3, NZ=1, Y=[['2+1i']], RHO=[[1]]); f = run('cchud', CASES['cchud'])
add('cchdd', R=[[str(z).strip('()').replace('j', 'i') for z in r] for r in f['R']], LDR=3, P=3, X=[['1+1i'], ['0.5'], ['2-1i']], Z=[[str(z).strip('()').replace('j', 'i') for z in r] for r in f['Z']], LDZ=3, NZ=1, Y=[['2+1i']], RHO=col(f['RHO']))
add('cchex', R=R, LDR=3, P=3, K=1, L=3, Z=Z, LDZ=3, NZ=1, JOB=1); add('crotg', CA='3+1i', CB='4-2i')
f = run('cnbfa', dict(ABE=ABE, LDA=4, N=4, ML=1, MU=1)); st = lambda M: [[str(z).strip('()').replace('j', 'i') for z in r] for r in M]
add('cnbdi', ABE=st(f['ABE']), LDA=4, N=4, ML=1, MU=1, IPVT=col(f['IPVT']))
# ---- EISPACK
S = [[5, 4, 1, 1], [4, 5, 1, 1], [1, 1, 4, 2], [1, 1, 2, 4]]; N4 = [[4, -5, 0, 3], [0, 4, -3, -5], [5, -3, 4, 0], [3, 0, 5, 4]]; I4 = [[float(i == j) for j in range(4)] for i in range(4)]; BB = [[10, 2, 3, 1], [2, 12, 1, 2], [3, 1, 11, 1], [1, 2, 1, 9]]
nn = dict(NM=4, N=4); AIh = [[0, 1, 0.5, 0], [-1, 0, 0, 1], [-0.5, 0, 0, 2], [0, -1, -2, 0]]; Low = [[S[i][j] if j <= i else 0 for j in range(4)] for i in range(4)]
add('rg', **nn, A=N4, MATZ=1); add('rs', **nn, A=S, MATZ=1); add('rgg', **nn, A=N4, B=BB, MATZ=1); add('rsg', **nn, A=S, B=BB, MATZ=1); add('rsgab', **nn, A=S, B=BB, MATZ=1); add('rsgba', **nn, A=S, B=BB, MATZ=1)
add('rsb', **nn, MB=2, A=[[0, 4], [1, 4], [1, 4], [1, 4]], MATZ=1); add('rsp', **nn, NV=10, A=col([S[i][j] for i in range(4) for j in range(i+1)]), MATZ=1)
add('rst', **nn, W=[[4], [4], [4], [4]], E=[[0], [1], [1], [1]], MATZ=1); T3 = [[0, 2, 1], [1, 3, 2], [0.5, 4, 1], [2, 1, 0]]; add('rt', **nn, A=T3, MATZ=1)
add('ch', **nn, AR=S, AI=AIh, MATZ=1); add('cg', **nn, AR=N4, AI=AIh, MATZ=1)
bal = run('balanc', dict(**nn, A=N4)); add('balbak', **nn, LOW=bal['LOW'], IGH=bal['IGH'], SCALE=col(bal['SCALE']), M=4, Z=I4)
eh = add('elmhes', **nn, LOW=1, IGH=4, A=N4); f = run('elmhes', eh); add('eltran', **nn, LOW=1, IGH=4, A=f['A'], INT=col(f['INT'])); z = run('eltran', CASES['eltran']); H = [[f['A'][i][j] if j >= i-1 else 0 for j in range(4)] for i in range(4)]
add('hqr2', **nn, LOW=1, IGH=4, H=H, Z=z['Z']); add('elmbak', NM=4, LOW=1, IGH=4, A=f['A'], INT=col(f['INT']), M=4, Z=I4)
q = run('hqr', dict(**nn, LOW=1, IGH=4, H=H)); add('invit', **nn, A=N4, WR=col(q['WR']), WI=col(q['WI']), SELECT=[['true']]*4, MM=4)
f = run('orthes', dict(**nn, LOW=1, IGH=4, A=N4)); add('ortran', **nn, LOW=1, IGH=4, A=f['A'], ORT=col(f['ORT'])); add('ortbak', NM=4, LOW=1, IGH=4, A=f['A'], ORT=col(f['ORT']), M=4, Z=I4)
f = run('tred1', add('tred1', **nn, A=S)); d, e, e2 = col(f['D']), col(f['E']), col(f['E2'])
add('tql1', N=4, D=d, E=e); add('imtql1', N=4, D=d, E=e); add('tql2', **nn, D=d, E=e, Z=I4); g = run('imtqlv', add('imtqlv', N=4, D=d, E=e, E2=e2))
add('tinvit', **nn, D=d, E=e, E2=e2, M=4, W=col(g['W']), IND=col(g['IND'])); z = run('tinvit', CASES['tinvit']); add('trbak1', **nn, A=f['A'], E=e, M=4, Z=z['Z'])
add('bisect', N=4, EPS1=0, D=d, E=e, E2=e2, LB=0, UB=20, MM=4); add('tridib', N=4, EPS1=0, D=d, E=e, E2=e2, M11=1, M=3); add('ratqr', N=4, EPS1=0, D=d, E=e, E2=e2, M=2, IND=[[0]]*4, TYPE='true', IDEF=0); add('tsturm', **nn, EPS1=0, D=d, E=e, E2=e2, LB=0, UB=20, MM=4)
add('figi', **nn, T=T3); add('figi2', **nn, T=T3); g = run('figi', CASES['figi']); add('bakvec', **nn, T=T3, E=col(g['E']), M=4, Z=I4)
SB = [[0, 4], [1, 4], [1, 4], [1, 4]]; add('bandr', **nn, MB=2, A=SB, MATZ='true'); g = run('rsb', CASES['rsb']); add('bandv', **nn, MBW=2, A=SB, E21=1, M=4, W=col(g['W']), NV=8); add('bqr', **nn, MB=2, A=SB, T=0, R=0, NV=20)
f = run('tred3', dict(N=4, NV=10, A=CASES['rsp']['A'])); add('trbak3', **nn, NV=10, A=col(f['A']), M=4, Z=I4)
f = run('reduc', add('reduc', **nn, A=S, B=BB)); add('reduc2', **nn, A=S, B=BB); add('rebak', **nn, B=f['B'], DL=col(f['DL']), M=4, Z=I4); add('rebakb', **nn, B=f['B'], DL=col(f['DL']), M=4, Z=I4)
f = run('qzhes', add('qzhes', **nn, A=N4, B=BB, MATZ='true')); f2 = run('qzit', add('qzit', **nn, A=f['A'], B=f['B'], EPS1=0, MATZ='true', Z=f['Z'])); f3 = run('qzval', add('qzval', **nn, A=f2['A'], B=f2['B'], MATZ='true', Z=f2['Z'])); add('qzvec', **nn, A=f3['A'], B=f3['B'], ALFR=col(f3['ALFR']), ALFI=col(f3['ALFI']), BETA=col(f3['BETA']), Z=f3['Z'])
add('minfit', NM=4, M=4, N=3, A=[r[:3] for r in X], IP=1, B=[[6], [5], [7], [10]])
f = run('htridi', add('htridi', **nn, AR=S, AI=AIh)); TAU = f['TAU']; add('htribk', **nn, AR=f['AR'], AI=f['AI'], TAU=TAU, M=4, ZR=I4)
A3 = [[S[i][j] if j <= i else -AIh[i][j] for j in range(4)] for i in range(4)]; f = run('htrid3', add('htrid3', **nn, A=A3)); add('htrib3', **nn, A=f['A'], TAU=f['TAU'], M=4, ZR=I4)
c = run('cbal', add('cbal', **nn, AR=N4, AI=AIh)); add('cbabk2', **nn, LOW=c['LOW'], IGH=c['IGH'], SCALE=col(c['SCALE']), M=4, ZR=I4, ZI=[[0]*4]*4)
f = run('comhes', add('comhes', **nn, LOW=1, IGH=4, AR=N4, AI=AIh)); hs = lambda M: [[M[i][j] if j >= i-1 else 0 for j in range(4)] for i in range(4)]
add('comlr', **nn, LOW=1, IGH=4, HR=hs(f['AR']), HI=hs(f['AI'])); add('comlr2', **nn, LOW=1, IGH=4, INT=col(f['INT']), HR=f['AR'], HI=f['AI']); add('combak', NM=4, LOW=1, IGH=4, AR=f['AR'], AI=f['AI'], INT=col(f['INT']), M=4, ZR=I4, ZI=[[0]*4]*4)
g = run('comlr', CASES['comlr']); f = run('corth', add('corth', **nn, LOW=1, IGH=4, AR=N4, AI=AIh)); add('comqr2', **nn, LOW=1, IGH=4, ORTR=col(f['ORTR']), ORTI=col(f['ORTI']), HR=f['AR'], HI=f['AI']); add('cortb', NM=4, LOW=1, IGH=4, AR=f['AR'], AI=f['AI'], ORTR=col(f['ORTR']), ORTI=col(f['ORTI']), M=4, ZR=I4, ZI=[[0]*4]*4)
f = run('comhes', CASES['comhes']); add('cinvit', **nn, AR=hs(f['AR']), AI=hs(f['AI']), WR=col(g['WR']), WI=col(g['WI']), SELECT=[['true']]*4, MM=4)
fl = lambda M: col([M[i][j] for j in range(4) for i in range(4)])
add('sgeev', A=fl(N4), LDA=4, N=4, LDV=4, JOB=1); add('cgeev', A=[['%d+%di' % (N4[i][j], 1 if i == j else 0)] for j in range(4) for i in range(4)], LDA=4, N=4, LDV=4, JOB=1); add('chiev', A=[[complex(S[i][j], AIh[i][j]).__str__().strip('()').replace('j', 'i')] for j in range(4) for i in range(4)], LDA=4, N=4, LDV=4, JOB=1); add('sspev', A=col(up(S)), N=4, LDV=4, JOB=1)
# ---- FISHPACK
M = N = 8; h = 1/M
gr = lambda f, M=M, N=N, o=0.0, k=1: [[f((i+o)*h, (j+o)*h) for j in range(N+k)] for i in range(M+k)]
z = [[0]]*(N+1); sp = lambda x, y: -2*math.pi**2*math.sin(math.pi*x)*math.sin(math.pi*y)
edge = lambda F: F
cm = dict(M=M, N=N, ELMBDA=0)
add('hwscrt', A=0, B=1, MBDCND=1, BDA=z, BDB=z, C=0, D=1, NBDCND=1, BDC=z, BDD=z, IDIMF=9, F=[[sp(i/8, j/8) if 0 < i < 8 and 0 < j < 8 else 0 for j in range(9)] for i in range(9)], **cm)
add('hstcrt', A=0, B=1, MBDCND=1, BDA=[[0]]*8, BDB=[[0]]*8, C=0, D=1, NBDCND=1, BDC=[[0]]*8, BDD=[[0]]*8, IDIMF=8, F=gr(sp, 8, 8, 0.5, 0), **cm)
pi = 3.141592
add('hwsplr', A=0, B=1, MBDCND=5, BDA=z, BDB=z, C=0, D=1.570796, NBDCND=3, BDC=z, BDD=z, IDIMF=9, F=[[1 if i == 8 else 16*(i/8)**2 for j in range(9)] for i in range(9)], **cm)
add('hstplr', A=0, B=1, MBDCND=5, BDA=[[0]]*8, BDB=[[1]]*8, C=0, D=1.570796, NBDCND=3, BDC=[[0]]*8, BDD=[[0]]*8, IDIMF=8, F=[[16*((i+.5)/8)**2]*8 for i in range(8)], **cm)
add('hwscyl', A=0, B=1, MBDCND=6, BDA=z, BDB=[[4*(j/8)**4] for j in range(9)], C=0, D=1, NBDCND=3, BDC=z, BDD=[[4*(i/8)**4] for i in range(9)], IDIMF=9, F=[[4*(i/8)**2*(j/8)**2*(4*(j/8)**2+3*(i/8)**2) for j in range(9)] for i in range(9)], **cm)
add('hstcyl', A=0, B=1, MBDCND=6, BDA=[[0]]*8, BDB=[[4*((j+.5)/8)**4] for j in range(8)], C=0, D=1, NBDCND=3, BDC=[[0]]*8, BDD=[[4*((i+.5)/8)**4] for i in range(8)], IDIMF=8, F=[[4*((i+.5)/8)**2*((j+.5)/8)**2*(4*((j+.5)/8)**2+3*((i+.5)/8)**2) for j in range(8)] for i in range(8)], **cm)
add('hwsssp', TS=0, TF=1.570796, MBDCND=6, BDTS=z, BDTF=z, PS=0, PF=6.283185, NBDCND=0, BDPS=z, BDPF=z, IDIMF=9, F=[[2-6*(math.sin(i*pi/16)*math.sin(j*2*pi/8))**2 for j in range(9)] for i in range(9)], **cm)
add('hstssp', A=0, B=3.141592, MBDCND=9, BDA=[[0]]*8, BDB=[[0]]*8, C=0, D=1.570796, NBDCND=3, BDC=[[0]]*8, BDD=[[0]]*8, IDIMF=8, M=8, N=8, ELMBDA=-1, F=[[math.cos((i+.5)*pi/8)*-3]*8 for i in range(8)])
add('hwscsp', INTL=0, TS=0, TF=1.570796, MBDCND=6, BDTS=z, BDTF=z, RS=0, RF=1, NBDCND=5, BDRS=z, BDRF=z, IDIMF=9, F=[[math.cos(i*pi/16)**4 if j == 8 else 12*(math.cos(i*pi/16)*j/8)**2 for j in range(9)] for i in range(9)], **cm)
add('hstcsp', INTL=0, A=0, B=3.141592, MBDCND=9, BDA=[[0]]*8, BDB=[[0]]*8, C=0, D=1, NBDCND=5, BDC=[[0]]*8, BDD=[[math.cos((i+.5)*pi/8)**4] for i in range(8)], IDIMF=8, F=[[12*(math.cos((i+.5)*pi/8)*(j+.5)/8)**2 for j in range(8)] for i in range(8)], **cm)
tri = dict(A=[[0]]+[[64]]*7, B=[[-128]]*8, C=[[64]]*7+[[0]])
Y8 = [[sp((i+1)/9, (j+1)/9) for j in range(8)] for i in range(8)]
add('genbun', NPEROD=1, N=8, MPEROD=1, M=8, IDIMY=8, Y=Y8, A=[[0]]+[[1]]*7, B=[[-4]]*8, C=[[1]]*7+[[0]]); add('cmgnbn', **CASES['genbun']); add('poistg', **CASES['genbun'])
bl = dict(NP=1, N=7, AN=[[0]]+[[1]]*6, BN=[[-2]]*7, CN=[[1]]*6+[[0]], MP=1, M=7, AM=[[0]]+[[1]]*6, BM=[[-2]]*7, CM=[[1]]*6+[[0]], IDIMY=7, Y=[r[:7] for r in Y8[:7]])
for n_ in ('blktri', 'cblktr'): add(n_, IFLG=0, **bl)
f = run('sgefa', dict(A=G, LDA=3, N=3))
# ---- variants that reach further auxiliary routines (not shown as examples)
VARIANTS = []
def var(n, **v): VARIANTS.append((n, {**CASES.get(n, {}), **v}))
for n_ in ('genbun', 'cmgnbn', 'poistg'):
    for np_ in ((0, 1, 2, 3, 4) if n_ != 'poistg' else (1, 2, 3, 4)): var(n_, NPEROD=np_)
    var(n_, NPEROD=2, N=7, IDIMY=8); var(n_, NPEROD=1, N=6); var(n_, NPEROD=3, N=5) 
    if n_ != 'poistg': var(n_, NPEROD=0, N=7)
    var(n_, MPEROD=0, A=[[1]]*8, C=[[1]]*8)
N7 = 15
for n_ in ('blktri', 'cblktr'):
    Y15 = [[sp((i+1)/16, (j+1)/16) for j in range(N7)] for i in range(7)]
    var(n_, NP=0, N=7, AN=[[1]]*7, CN=[[1]]*7, BN=[[-2.5]]*7); var(n_, MP=0, AM=[[1]]*7, CM=[[1]]*7, BM=[[-2.5]]*7)
    var(n_, N=N7, AN=[[0]]+[[1+j/9] for j in range(N7-1)], BN=[[-3-j/5] for j in range(N7)], CN=[[1+j/7] for j in range(N7-1)]+[[0]], Y=Y15); var(n_, NP=0, MP=0, N=N7, AN=[[1]]*N7, CN=[[1]]*N7, BN=[[-2.5]]*N7, AM=[[1]]*7, CM=[[1]]*7, BM=[[-2.5]]*7, Y=Y15)
var('hstcsp', B=3.14159, NBDCND=3, BDD=[[0]]*8, ELMBDA=-1); var('hstcsp', B=3.14159, NBDCND=1, C=0.5); var('hwscsp', MBDCND=3, NBDCND=1, RS=0.5)
xs = [[0], [1], [2], [3], [4], [5], [6]]; ys = [[0], [2], [1], [3], [0], [4], [5]]
for p in 'ds':
    nm = 'dpchic' if p == 'd' else 'pchic'
    for sw in (0, 1, -1, 10): VARIANTS.append((nm, dict(IC=[[0], [0]], VC=[[0], [0]], SWITCH=sw, N=7, X=xs, F=[[y[0] for y in ys]], INCFD=1, WK=[], NWK=20)))
    VARIANTS.append((nm, dict(IC=[[1], [2]], VC=[[1], [0]], SWITCH=1, N=7, X=xs, F=[[y[0] for y in ys]], INCFD=1, WK=[], NWK=20))); VARIANTS.append((nm, dict(IC=[[3], [4]], VC=[[1], [0]], SWITCH=-1, N=7, X=xs, F=[[y[0] for y in ys]], INCFD=1, WK=[], NWK=20)))
for p in ('dw', 'w'):
    w_ = [[1, 1, 1, 3], [1, -1, 0, 0], [1, 0, 2, 1], [0, 1, 1, 2], [2, 1, 0, 1]]
    VARIANTS.append((p+'nnls', dict(W=w_, MDW=5, ME=1, MA=4, N=3, L=1, PRGOPT=[[1]], IWORK=[[40], [20]], WORK=[])))
    VARIANTS.append((p+'nnls', dict(W=w_, MDW=5, ME=2, MA=3, N=3, L=0, PRGOPT=[[1]], IWORK=[[40], [20]], WORK=[])))
# ---- others
for p in 'ds': add(p + 'copym', N=3, **{p.upper() + 'X': [[1], [2], [3]]}, INCX=1, INCY=1)
add('icopy', N=3, IX=[[1], [2], [3]], INCX=1, INCY=1); add('rpzero', N=3, A=[[1], [-6], [11], [-6]], IFLG=0); add('cpzero', IN=3, A=[[1], [-6], [11], [-6]], IFLG=0)
for n_ in 'dqk31 dqk41 dqk51 qk31 qk41 qk51'.split(): add(n_, F='exp(-x^2)', A=0, B=1)
tr = dict(N=3, NELT=5, IA=[[1], [2], [2], [3], [3]], JA=[[1], [1], [2], [2], [3]], A=[[4], [-1], [4], [-1], [4]], ISYM=1)
for p in 'ds': add(p + 'cpplt', **tr, IUNIT=6); add(p + 'tout', **tr, SOLN=[[1]]*3, RHS=[[1], [2], [3]], IUNIT=6, JOB=3)
XX = [[i*0.5] for i in range(11)]; 
for n_, p in (('defc', 'd'), ('efc', 's')): add(n_, NDATA=11, XDATA=XX, YDATA=[[math.sin(i*.5)] for i in range(11)], SDDATA=[[1]]*11, NORD=4, NBKPT=10, BKPT=[[-3], [-2], [-1], [0], [1.6], [3.3], [5], [6], [7], [8]], MDEIN=1, LW=600)
add('rgauss', XMEAN=0, SD=1); add('runif', T=[[0]]*33, N=32); add('xsetua', IUNITA=[[6]], N=1); add('xgetua'); add('xgetun'); add('numxer')
if __name__ == '__main__':
    import signal
    from compare import compare, F
    res = {}
    for n, v in CASES.items():
        c = E.CATALOG[n]; 
        if any(a['k'] == 'f' for a in c['args']) or n in ('dcpplt', 'scpplt', 'dtout', 'stout', 'crotg', 'xgetua', 'xsetua', 'xgetun', 'numxer', 'rgauss'): continue
        o = E.call(n, v)
        if o['messages']: print('MSG', n, o['messages'][:2])
        # rebuild storage exactly as the engine does
        ar = []; keep = E.routine
        def grab(nm):
            def g(*refs): ar[:] = [list(r[0]) for r in refs]; return keep(nm)(*refs)
            return g
        E.routine = grab; E.call(n, v); E.routine = keep
        args = [(a['t'], x[:2000] if a['k'] == 'a' else x[:1]) for a, x in zip(c['args'], ar)]
        res[n] = compare(n, args)[0]
    vr = []; per = {}
    for n, v in VARIANTS:
        c = E.CATALOG[n]; ar = []; keep = E.routine
        def grab(nm):
            def g(*refs):
                if nm == n: ar[:] = [list(r[0]) for r in refs]
                return keep(nm)(*refs)
            return g
        E.routine = grab
        try: E.call(n, v)
        except Exception as e: print('VAR', n, e)
        E.routine = keep
        args = [(a['t'], x[:2000] if a['k'] == 'a' else x[:1]) for a, x in zip(c['args'], ar)]
        e = compare(n, args)[0]; res[n] = max(res.get(n, 0), e); vr.append(e)
        if e: print('variant', n, {k: q for k, q in v.items() if not isinstance(q, list)}, e)
    print('variants', len(vr), 'identical', sum(e == 0 for e in vr))
    json.dump(res, open('/tmp/cases_res.json', 'w'))
    D = [n for n in res if n[0] == 'd']; print(len(res), 'compared; double', len(D), 'identical', sum(res[n] == 0 for n in D), '<=1e-14', sum(res[n] <= 1e-14 for n in D))
    print('single >1e-4', sorted((round(e, 5), n) for n, e in res.items() if n not in D and e > 1e-4)); print('double>1e-14', [(n, res[n]) for n in D if res[n] > 1e-14])
