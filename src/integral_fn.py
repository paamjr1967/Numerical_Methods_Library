"""Real Netlib Fullerton and Amos functions, shared double recurrences."""
from pathlib import Path
import json
import math as m
import numpy as np
from series import evaluate
CO=json.loads(Path(__file__).with_name('functions07.json').read_text())
OPS=dict(E1='Exponential integral E1',EI='Exponential integral Ei',SPENC='Real dilogarithm',
         GAMLN='Log gamma for positive arguments',GAMRN='Gamma ratio with half increment')
NAMES=[p+k for p in ('','D') for k in OPS]

def cs(k,x): return float(evaluate(CO[k],x,np.float64))

def e1(x):
    """Real principal value for negative x. Zero is singular."""
    if x==0: raise ValueError('E1 and Ei are singular at zero.')
    if x<=-32: k,t='AE10',64/x+1
    elif x<=-8: k,t='AE11',(64/x+5)/3
    elif x<=-4: k,t='AE12',16/x+3
    elif x<=-1: return -m.log(-x)+cs('E11',(2*x+5)/3)
    elif x<=1: return -m.log(abs(x))-.6875+x+cs('E12',x)
    elif x<=4: k,t='AE13',(8/x-5)/3
    else: k,t='AE14',8/x-1
    f=1+cs(k,t)
    if x<-709: return -m.exp(-x-m.log(-x)+m.log(f))
    return m.exp(-x)/x*f

def spence(x):
    """Real part of Li2(x), including the branch beyond unity."""
    def core(y): return y*(1+cs('SPEN',4*y-1))
    c=m.pi*m.pi/6
    if x<=-1:
        a=m.log1p(-x)
        return -c-.5*a*(2*m.log(-x)-a)+core(1/(1-x))
    if x<0: return -.5*m.log1p(-x)**2-core(x/(x-1))
    if x<=.5: return core(x)
    if x<1: return c-m.log(x)*m.log1p(-x)-core(1-x)
    if x==1: return c
    if x<=2: return c-.5*m.log(x)*(2*m.log(x-1)-m.log(x))+core((x-1)/x)
    return 2*c-.5*m.log(x)**2-core(1/x)

def gamma_series(x,ratio):
    if x<=0: raise ValueError('Use a strictly positive argument.')
    if not ratio and x<=100 and x==int(x): return CO['dgamln'][int(x)-1]
    n=max(0,10-int(x))
    y=x+n
    if ratio:
        z=y-.25
        s=0.
        for c in reversed(CO['dgamrn']): s=c+s/z/z
        s/=m.sqrt(z)
        for i in range(n): s*=1+.5/(x+i)
        return s
    terms=CO['dgamln']
    s=0.
    for c in reversed(terms[100:122]): s=c+s/y/y
    return (y-.5)*m.log(y)-y+.5*terms[-1]+s/y-m.fsum(m.log(x+i) for i in range(n))

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        def handle(p,op=op,T=np.float64 if name.startswith('D') else np.float32):
            with np.errstate(over='raise',invalid='raise'):
                x=api.real(T(api.real(p['x'])))
                if op=='EI': v=-e1(-x)
                elif op=='E1': v=e1(x)
                elif op=='SPENC': v=spence(x)
                else: v=gamma_series(x,op=='GAMRN')
                return api.result({'Value':api.real(T(v))})
        desc={'GAMRN':'Gamma(x) / Gamma(x + 1/2), x > 0.','GAMLN':'Natural log of Gamma(x), x > 0.',
              'SPENC':'Real part of Li2(x).'}.get(op,'Real principal value. Exclude zero.')
        api.register(name.lower(),'C · Real special functions',name+' · '+OPS[op],'SLATEC · '+('double' if name.startswith('D') else 'single I/O'),desc,[api.F('x','Argument x',.5)],handle)
