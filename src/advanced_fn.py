"""Real special functions using Fullerton and Amos tables from Netlib."""
import math as m
import json
from pathlib import Path
import numpy as np
from special import logbeta
from series import evaluate

CO=json.loads(Path(__file__).with_name('functions06.json').read_text())
PAIRS={'SINDG':'DSINDG','COSDG':'DCOSDG','EXPREL':'DEXPRL','PSI':'DPSI','PSIXN':'DPSIXN',
       'DAWS':'DDAWS','BETAI':'DBETAI','R9PAK':'D9PAK'}
TITLES=dict(SINDG='Sine in degrees',COSDG='Cosine in degrees',EXPREL='Relative exponential',
 PSI='Digamma',PSIXN='Integer digamma',DAWS='Dawson integral',BETAI='Regularized incomplete beta',R9PAK='Binary scaling')
MAP={k:op for op,dp in PAIRS.items() for k in (op,dp)}
NAMES=list(MAP)

def cs(k,x): return float(evaluate(CO[k],x,np.float64))

def psi(x):
    """Real logarithmic gamma derivative away from nonpositive integers."""
    if x<=0 and x==m.floor(x): raise ValueError('Digamma has a pole here.')
    y=abs(x)
    if y<=10:
        n=m.floor(x)
        v=cs('PSI',2*(x-n)-1)
        if n<1: return v-m.fsum(1/(x+i) for i in range(1-n))
        return v+m.fsum(1/(x-n+i) for i in range(1,n))
    v=m.log(y)-.5/x+cs('APSI',2*(10/y)**2-1)
    return v-m.pi/m.tan(m.pi*m.remainder(x,1)) if x<0 else v

def integer_psi(n):
    """Integer table through 100 followed by an asymptotic series."""
    if n<=100: return CO['INTPSI'][n-1]
    return m.log(n)-.5/n-m.fsum(c/n**(2*i) for i,c in enumerate(CO['INTPSI'][100:],1))

def dawson(x):
    y=abs(x)
    if y<=1: return x*(.75+cs('DAW',2*y*y-1))
    if y<=4: return x*(.25+cs('DAW2',.125*y*y-1))
    if y>7e7: return .5/x
    return (.5+cs('DAWA',32/(y*y)-1))/x

def betai(x,p,q):
    """Fullerton split series. Retain logarithmic scale for the finite terms."""
    if not 0<=x<=1 or not (1e-8<=p<=10000 and 1e-8<=q<=10000):
        raise ValueError('Use 0 <= x <= 1 and shape parameters in [1e-8, 10000].')
    if x==0 or x==1: return x
    flip=x>=.8 or (x>=.2 and q>p)
    if flip: x,p,q=1-x,q,p
    ps=q%1 or 1.
    logx=m.log(x)
    v=m.exp(p*logx-logbeta(ps,p)-m.log(p))
    term=v*p
    if ps!=1:
        for i in range(1,1+max(4,int(-37/logx))):
            term*=(i-ps)*x/i
            v+=term/(p+i)
    if q>1:
        l=m.log1p(-x)
        logterm=p*logx+q*l-logbeta(p,q)-m.log(q)
        terms=[]
        for i in range(1,m.ceil(q)):
            logterm+=m.log((q-i+1)/(p+q-i))-l
            terms.append(m.exp(logterm))
        v+=m.fsum(terms)
    return min(1.,max(0.,1-v if flip else v))

def exprel(x):
    if abs(x)>.5:
        if x>709: return m.exp(x-m.log(x))-1/x
        return (m.exp(x)-1)/x
    s=1.
    for i in reversed(range(2,20)): s=1+x*s/i
    return s

def register(api):
    for name,op in MAP.items():
        fields=[api.F('x','Angle in degrees' if op.endswith('DG') else 'Argument x',30 if op.endswith('DG') else .5)]
        desc=TITLES[op]+'.'
        if op=='PSIXN': fields=[api.F('n','Positive integer',5)]
        if op=='BETAI':
            fields.extend([api.F('p','Shape p',2),api.F('q','Shape q',3)])
            desc='0 <= x <= 1. Use shape parameters in [1e-8, 10000].'
        if op=='R9PAK':
            fields.append(api.F('n','Binary exponent',4))
            desc='Return x times 2 raised to n.'
        if op=='EXPREL': desc='(exp(x) - 1) / x with limiting value 1 at zero.'
        if op=='PSI': desc='Exclude zero and negative integers.'
        def handle(p,op=op,T=np.float64 if name.startswith('D') else np.float32):
            def cast(x): return api.real(T(api.real(x)))
            with np.errstate(over='raise',invalid='raise'):
                x=cast(p.get('x',0))
                if op=='BETAI': v=betai(x,cast(p['p']),cast(p['q']))
                elif op=='PSIXN': v=integer_psi(api.integer(p['n'],1,2147483647))
                elif op=='PSI': v=psi(x)
                elif op=='EXPREL': v=exprel(x)
                elif op=='R9PAK': v=m.ldexp(x,api.integer(p['n'],-4096,4096))
                elif op=='DAWS': v=dawson(x)
                else:
                    angle=m.remainder(x,360)
                    v=(m.sin if op=='SINDG' else m.cos)(m.radians(angle))
                    if angle%90==0: v=round(v)
                return api.result({'Value':cast(v)})
        api.register(name.lower(),'C · Real special functions',name+' · '+TITLES[op],
         'SLATEC · '+('double' if name.startswith('D') else 'single I/O'),desc,fields,handle)
