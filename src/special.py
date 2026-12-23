"""Real-valued FNLIB adaptations, based on W. Fullerton's Netlib routines.
Chebyshev constants in fn_coeff.json. Single variants round input and output,
using the same double precision internal recurrences as the D variants.
"""
import json
import math as m
from pathlib import Path
import numpy as np
from series import evaluate

CO=json.loads(Path(__file__).with_name('fn_coeff.json').read_text())
SQ=.5*m.log(2*m.pi)
def cs(key,x):
    return float(evaluate(CO[key],x,np.float64))

def lnrel(x):
    if x<=-1: raise ValueError('log(1+x) requires x > −1.')
    return x*(1-x*cs('ALNR',x/.375)) if abs(x)<=.375 else m.log(1+x)

def unpack(x):
    """Return signed fraction and integer exponent, including (0,0)."""
    if not m.isfinite(x): raise ValueError("Finite argument required.")
    y=abs(x)
    n=0
    if y:
        while y<.5: y*=2; n-=1
        while y>=1: y*=.5; n+=1
    return m.copysign(y,x),n

def cube(x):
    if x==0: return x
    y,n=unpack(abs(x))
    k=int(n/3)
    z=.439581+y*(.928549+y*(-.512653+y*.144586))
    for _ in range(3): z+=(y-z*z*z)/(3*z*z)
    return m.copysign(m.ldexp(z*2**((n-3*k)/3),k),x)

def error_fn(x,complement):
    y=abs(x)
    if y<=1:
        v=2*x/m.sqrt(m.pi) if y<1.5e-8 else x*(1+cs('ERF',2*x*x-1))
        return 1-v if complement else v
    if y>28: v=0.
    else:
        t=y*y
        c=cs('ERC2',(8/t-5)/3) if y<=2 else cs('ERFC',8/t-1)
        v=m.exp(-t)/y*(.5+c)
    if complement: return 2-v if x<0 else v
    return m.copysign(1-v,x)

def correction(x):
    if x<10: raise ValueError('Stirling correction requires x ≥ 10.')
    return cs('ALGM',2*(10/x)**2-1)/x if x<9e7 else (1/12)/x

def limits(T):
    out=[]
    for s,y in ((1,-m.log(np.finfo(T).tiny)),(-1,m.log(np.finfo(T).max))):
        x=y
        for _ in range(10):
            old=x
            z=m.log(x)
            x-=x*((x+s*.5)*z-x+(-.2258 if s==1 else .9189)-y)/(x*z+s*.5)
            if abs(old-x)<.005: break
        out.append(x-.01)
    return max(-out[0],1-out[1]),out[1]

def gamma_small(x):
    n=m.floor(x)
    y=x-n
    v=.9375+cs('GAM',2*y-1)
    if n<1:
        for i in range(1-n): v/=x+i
    else:
        for i in range(1,n): v*=y+i
    return v

def gamma_value(x,op):
    if x<=0 and x.is_integer():
        if op=='GAMR': return 0.
        raise ValueError('Gamma has a pole at this argument.')
    sign=-1 if x<0 and int(-x)%2==0 else 1
    y=abs(x)
    if y<=10:
        g=gamma_small(x)
        if op=='GAMMA': return g
        if op=='GAMR': return 1/g
        logg=m.log(abs(g)) if m.isfinite(g) else -m.log(y)
    else:
        logg=(y-.5)*m.log(y)-y+SQ+correction(y)
        if x<0:
            logg=m.log(m.pi)-m.log(y)-m.log(abs(m.sin(m.pi*m.remainder(y,1))))-logg
    if op=='GAMMA': return sign*m.exp(logg)
    if op=='GAMR': return sign*m.exp(-logg)
    if op=='ALGAMS': return logg,sign
    return logg

def logbeta(a,b):
    p,q=sorted((a,b))
    if p<=0: raise ValueError('Both parameters must be positive.')
    if q<10: return gamma_value(p,'ALNGAM')+gamma_value(q,'ALNGAM')-gamma_value(p+q,'ALNGAM')
    if not m.isfinite(p+q): raise ValueError('Parameter sum exceeds numerical range.')
    corr=correction(q)-correction(p+q)
    t=-p/(p+q)
    if p<10: return gamma_value(p,'ALNGAM')+corr+p-p*m.log(p+q)+(q-.5)*lnrel(t)
    return -.5*m.log(q)+SQ+corr+correction(p)+(p-.5)*m.log(-t)+q*lnrel(t)

def choose(n,k):
    k=min(k,n-k)
    if k<0: raise ValueError('Require 0 ≤ k ≤ n.')
    if k<=20:
        v=1.
        for i in range(1,k+1): v*=(n-i+1)/i
    else:
        a,b,c=n+1,k+1,n-k+1
        r=correction(a)-correction(b)-correction(c)
        v=m.exp(b*m.log(c/b)-a*lnrel(-k/a)-.5*m.log(a*c/b)+1-SQ+r)
    return round(v) if v<2**52 else v

def phase(n,x):
    if not 4<=x<=1/np.finfo(float).eps: raise ValueError('Phase requires 4 ≤ x ≤ 2^52.')
    t=(128/x**2-5)/3 if x<=8 else 128/x**2-1
    a=cs('BM'+str(n)+('' if x<=8 else '2'),t)
    b=cs('BT'+str(n)+'2' if x<=8 else 'BTH'+str(n),t)
    return (.75+a)/m.sqrt(x), x-(2*n+1)*m.pi/4+b/x

def bessel(kind,n,x,scaled=False):
    y=abs(x)
    if kind in 'KY' and x<=0: raise ValueError('Use a strictly positive argument for K or Y.')
    if kind in 'JY':
        if y>4:
            amp,angle=phase(n,y)
            if kind=='Y': return amp*m.sin(angle)
            return amp*m.cos(angle)*(-1 if n and x<0 else 1)
        z=.125*y*y-1
        if kind=='J': return x*(.25+cs('BJ1',z)) if n else cs('BJ0',z)
        j=bessel('J',n,x)
        return 2/m.pi*(m.log(x)-m.log(2))*j+((.5+cs('BY1',z))/x if n else .375+cs('BY0',z))
    order=str(n)
    if kind=='I':
        if y<=3:
            z=y*y/4.5-1
            v=x*(.875+cs('BI1',z)) if n else 2.75+cs('BI0',z)
            return v*m.exp(-y) if scaled else v
        r=cs('AI'+order,(48/y-11)/5) if y<=8 else cs('AI'+order+'2',16/y-1)
        v=(.375+r)/m.sqrt(y)
        if n and x<0: v=-v
        return v if scaled else (v*m.exp(y) if y<709 else m.copysign(m.exp(y+m.log(abs(v))),v))
    if y<=2:
        z=.5*x*x-1
        v=(m.log(x)-m.log(2))*bessel('I',n,x)
        v=v+(.75+cs('BK1',z))/x if n else -v-.25+cs('BK0',z)
        return v*m.exp(x) if scaled else v
    r=cs('AK'+order,(16/x-5)/3) if x<=8 else cs('AK'+order+'2',16/x-1)
    v=(1.25+r)/m.sqrt(x)
    return v if scaled else v*m.exp(-x)

PAIRS='ACOSH DACOSH ASINH DASINH ATANH DATANH ALNREL DLNREL CBRT DCBRT R9UPAK D9UPAK ERF DERF ERFC DERFC GAMMA DGAMMA GAMR DGAMR ALNGAM DLNGAM ALGAMS DLGAMS GAMLIM DGAMLM R9LGMC D9LGMC BETA DBETA ALBETA DLBETA FAC DFAC BINOM DBINOM'.split()
for k in 'JYIK':
    for i in '01':
        PAIRS.extend(['BES'+k+i,'DBES'+k+i])
        if k in 'IK': PAIRS.extend(['BES'+k+i+'E','DBS'+k+i+'E'])
MAP={name:PAIRS[i-i%2] for i,name in enumerate(PAIRS)}
MAP.update(D9B0MP='D9B0MP',D9B1MP='D9B1MP')
NAMES=list(MAP)
LABELS=dict(ACOSH='Inverse hyperbolic cosine',ASINH='Inverse hyperbolic sine',ATANH='Inverse hyperbolic tangent',
 ALNREL='Accurate log(1+x)',CBRT='Real cube root',R9UPAK='Binary fraction and exponent',ERF='Error function',
 ERFC='Complementary error function',GAMMA='Gamma',GAMR='Reciprocal gamma',ALNGAM='Log absolute gamma',
 ALGAMS='Log absolute gamma and sign',GAMLIM='Gamma argument limits',R9LGMC='Stirling correction',
 BETA='Beta',ALBETA='Log beta',FAC='Factorial',BINOM='Binomial coefficient',
 D9B0MP='Order 0 amplitude and phase',D9B1MP='Order 1 amplitude and phase')

def scalar(op,x,T):
    y=abs(x)
    if op=='ACOSH':
        if x<1: raise ValueError('Require x ≥ 1.')
        return m.log1p((x-1)+m.sqrt((x-1)*(x+1))) if x<9e7 else m.log(x)+m.log(2)
    if op=='ASINH':
        if y<=1: return x*(1+cs('ASNH',2*x*x-1))
        return m.copysign(m.log(y+m.sqrt(y*y+1)) if y<9e7 else m.log(y)+m.log(2),x)
    if op=='ATANH':
        if y>=1: raise ValueError('Require |x| < 1.')
        return x*(1+cs('ATNH',8*x*x-1)) if y<=.5 else .5*m.log((1+x)/(1-x))
    if op=='ALNREL': return lnrel(x)
    if op=='CBRT': return cube(x)
    if op=='R9UPAK': return unpack(x)
    if op in ('ERF','ERFC'): return error_fn(x,op=='ERFC')
    if op=='GAMLIM': return limits(T)
    if op=='R9LGMC': return correction(x)
    if op.startswith('D9B'): return phase(int(op[3]),x)
    if op.startswith('BES'): return bessel(op[3],int(op[4]),x,op.endswith('E'))
    if op=='FAC': return m.factorial(int(x)) if x<=30 else m.exp(gamma_value(x+1,'ALNGAM'))
    return gamma_value(x,op)

def register(api):
    for name,op in MAP.items():
        T=np.float64 if name.startswith('D') else np.float32
        title=LABELS.get(op)
        if op.startswith('BES'):
            title='Bessel '+op[3:5]+(' · scaled' if op.endswith('E') else '')
        fields=[api.F('x','Argument x',{'ACOSH':2,'R9LGMC':12,'D9B0MP':5,'D9B1MP':5,'FAC':6}.get(op,.5))]
        if op=='GAMLIM': fields=[]
        if op in ('BETA','ALBETA'): fields=[api.F('a','a',2),api.F('b','b',3)]
        if op=='BINOM': fields=[api.F('n','n',10),api.F('k','k',3)]
        def handle(p,T=T,op=op):
            def cast(v): return api.real(T(api.real(v)))
            if op=='BINOM':
                v=choose(api.integer(p['n'],0,2147483647),api.integer(p['k'],0,2147483647))
            elif op in ('BETA','ALBETA'):
                a,b=cast(p['a']),cast(p['b'])
                v=logbeta(a,b)
                if op=='BETA':
                    v=gamma_small(a)*(gamma_small(b)/gamma_small(a+b)) if min(a,b)>.000001 and a+b<=10 else m.exp(v)
            else:
                x=cast(p.get('x',0))
                if op=='FAC': x=float(api.integer(p['x'],0,170 if T==np.float64 else 34))
                v=scalar(op,x,T)
            if isinstance(v,tuple):
                labels={'ALGAMS':['Log magnitude','Sign'],'GAMLIM':['Lower limit','Upper limit'],'R9UPAK':['Fraction','Exponent']}.get(op,['Amplitude','Phase (rad)'])
                return api.result(dict(zip(labels,map(cast,v))))
            return api.result({'Value':cast(v)})
        api.register(name.lower(),'C · Bessel functions' if op.startswith(('BES','D9B')) else 'C · Real special functions',
          name+' · '+title,'SLATEC / FNLIB · '+('double' if T==np.float64 else 'single I/O'),
          title+'. '+('K and Y require x > 0. Scaled I uses exp(−|x|), scaled K uses exp(x).' if op.startswith('BES') else 'Real domain. See the manual for argument limits.'),fields,handle)
