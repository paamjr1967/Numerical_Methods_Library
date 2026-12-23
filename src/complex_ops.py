"""Complex scalar adapters. C uses single I/O and Z uses double I/O."""
import math as m
import cmath as cm
import numpy as np

OPS=dict(ZABS='Modulus',CARG='Argument (radians)',ZMLT='Product',ZDIV='Scaled division',CDIV='Scaled division',
 ZEXP='Exponential',ZLOG='Natural logarithm',CLOG10='Base-ten logarithm',CLNREL='Accurate log(1+z)',
 CEXPRL='Relative exponential',ZSQRT='Principal square root',CSROOT='Principal square root',CCBRT='Principal cube root',
 ZSHCH='Hyperbolic sine and cosine',CSHCH='Hyperbolic sine and cosine',CSINH='Hyperbolic sine',CCOSH='Hyperbolic cosine',
 CTAN='Tangent',CCOT='Cotangent',CTANH='Hyperbolic tangent',CATAN='Inverse tangent',
 CATANH='Inverse hyperbolic tangent',CACOS='Inverse cosine',CASIN='Inverse sine',CASINH='Inverse hyperbolic sine',CACOSH='Inverse hyperbolic cosine')
NAMES=list(OPS)

def divide(z,w):
    s=max(abs(w.real),abs(w.imag))
    if not s: raise ValueError('Zero denominator.')
    b=w/s
    return (z/s)*b.conjugate()/(b.real*b.real+b.imag*b.imag)

def tangent(z,cot=False):
    x,y=z.real,z.imag
    if abs(y)>350: return complex(0,m.copysign(1,y)*(-1 if cot else 1))
    a=m.sin(x) if cot else m.cos(x)
    d=a*a+m.sinh(y)**2
    if not d: raise ValueError('Trigonometric pole.')
    return complex(m.sin(2*x),(-1 if cot else 1)*m.sinh(2*y))/(2*d)

def atan(z):
    x,y=z.real,z.imag
    if not x and abs(y)==1: raise ValueError('Inverse tangent singularity.')
    if y<0: return atan(z.conjugate()).conjugate()
    return complex(.5*m.atan2(2*x,1-x*x-y*y),.25*m.log1p(4*y/(x*x+(1-y)**2)))

def compute(op,z,w=0j):
    x,y=z.real,z.imag
    r=m.hypot(x,y)
    angle=m.atan2(y,x) if r else 0.
    if op=='ZABS': return r
    if op=='CARG': return angle
    if op=='ZMLT': return complex(x*w.real-y*w.imag,x*w.imag+y*w.real)
    if op in ('CDIV','ZDIV'): return divide(z,w)
    if op=='ZEXP': return cm.rect(m.exp(x),y)
    if op in ('ZLOG','CLOG10'):
        if not r: raise ValueError('Logarithm undefined at zero.')
        v=complex(m.log(r),angle)
        return v if op=='ZLOG' else v/m.log(10)
    if op=='CLNREL':
        if r>.375: return cm.log(1+z)
        return complex(.5*m.log1p(2*x+r*r),m.atan2(y,1+x))
    if op=='CEXPRL':
        if r>.5: return (cm.exp(z)-1)/z
        v=1+0j
        for j in range(20,1,-1): v=1+v*z/j
        return v
    if op=='CCBRT': return cm.rect(m.cbrt(r),angle/3)
    if op in ('CSROOT','ZSQRT'):
        if not r: return 0j
        if not m.isfinite(r): return cm.sqrt(z)
        h=m.sqrt(r)*m.sqrt(.5*(1+abs(x)/r))
        return complex(h,.5*(y/h)) if x>=0 else complex(.5*(abs(y)/h),m.copysign(h,y))
    if op in ('CSHCH','ZSHCH','CCOSH','CSINH'):
        a,b=m.sinh(x),m.cosh(x)
        s,c=m.sin(y),m.cos(y)
        pair=complex(a*c,b*s),complex(b*c,a*s)
        return pair[0] if op=='CSINH' else pair[1] if op=='CCOSH' else pair
    if op in ('CTAN','CCOT'): return tangent(z,op=='CCOT')
    if op=='CTANH': return -1j*tangent(1j*z)
    if op=='CATAN': return atan(z)
    if op=='CATANH': return -1j*atan(complex(-y,x))
    if op=='CASINH': return -1j*cm.asin(1j*z)
    if op=='CACOSH': return (1j if m.copysign(1,y)>0 else -1j)*cm.acos(z)
    if op=='CACOS': return m.pi/2-cm.asin(z)
    if op=='CASIN':
        if r<.25:
            term=total=z
            for j in range(1,16):
                term*=z*z*(2*j-1)**2/(2*j*(2*j+1))
                total+=term
            return total
        return cm.asin(z)
    raise ValueError('Unknown complex operation.')

def register(api):
    for op,title in OPS.items():
        fields=[api.F('re','Real part of z',.5),api.F('im','Imaginary part of z',.25)]
        if op in ('ZMLT','ZDIV','CDIV'): fields+=[api.F('wr','Real part of w',2),api.F('wi','Imaginary part of w',-1)]
        def handle(p,op=op,T=np.float64 if op.startswith('Z') else np.float32):
            def cast(v): return api.real(T(api.real(v)))
            with np.errstate(over='raise',invalid='raise'):
                z=complex(cast(p['re']),cast(p['im']))
                w=complex(cast(p.get('wr',0)),cast(p.get('wi',0)))
                v=compute(op,z,w)
                if op in ('ZABS','CARG'): return api.result({'Value':cast(v)})
                if isinstance(v,tuple):
                    return api.result({},['Function','Real','Imaginary'],[[k,cast(a.real),cast(a.imag)] for k,a in zip(('sinh','cosh'),v)])
                return api.result({'Real':cast(v.real),'Imaginary':cast(v.imag)})
        api.register(op.lower(),'C · Complex functions',op+' · '+title,'SLATEC · '+('double' if op.startswith('Z') else 'single I/O'),
          'Principal values, radians. Enter real and imaginary components separately.',fields,handle)
