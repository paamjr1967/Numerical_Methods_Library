'''Reduced FNLIB complex gamma, psi and beta interfaces.
Shift to the right half-plane and apply the Stirling expansion.
'''
import math,cmath
import numpy as np
from complex_cyl import B

OPS={'CGAMMA':'Gamma','CGAMR':'Reciprocal gamma','CLNGAM':'Log gamma',
     'CPSI':'Digamma','CBETA':'Beta','CLBETA':'Log beta'}
NAMES=list(OPS)

def pole(z):
    return z.imag==0 and z.real<=0 and z.real.is_integer()

def expansion(z,psi=False):
    if pole(z):raise ValueError('Gamma and digamma have a pole here.')
    corrections=[]
    while z.real<16:
        corrections.append(1/z if psi else cmath.log(z))
        z+=1
    if psi:value=cmath.log(z)-.5/z
    else:value=(z-.5)*cmath.log(z)-z+.5*math.log(2*math.pi)
    for j,(num,den) in enumerate(B[:10],1):
        term=num/(den*2*j)*z**(-2*j)
        value+=-term if psi else term*z/(2*j-1)
    return value-complex(math.fsum(v.real for v in corrections),math.fsum(v.imag for v in corrections))

def evaluate(k,z,w):
    if k=='CGAMR' and pole(z):return 0j
    if k=='CPSI':return expansion(z,True)
    if k in ('CBETA','CLBETA'):
        if min(z.real,w.real)<=0:raise ValueError('Both beta arguments need positive real parts.')
        v=expansion(z)+expansion(w)-expansion(z+w)
    else:v=expansion(z)
    if k in ('CLNGAM','CLBETA'):return v
    if k=='CGAMR':v=-v
    if v.real>math.log(np.finfo(np.float32).max):raise ValueError('Magnitude too large. Use a logarithmic entry.')
    out=cmath.exp(v)
    if z.imag==0 and w.imag==0:out=complex(out.real,0)
    return out

def register(api):
    for k,title in OPS.items():
        beta=k in ('CBETA','CLBETA')
        fields=[api.F('re','Real part of z',1),api.F('im','Imaginary part of z',.5)]
        if beta:fields.extend([api.F('wr','Real part of w',2),api.F('wi','Imaginary part of w',0)])
        def handle(p,key=k):
            with np.errstate(over='raise',invalid='raise',under='ignore'):
                def cast(x):return api.real(np.float32(api.real(x)))
                z=complex(cast(p['re']),cast(p['im']))
                w=complex(cast(p.get('wr',0)),cast(p.get('wi',0)))
                if max(abs(z),abs(w))>100:raise ValueError('Use modulus at most 100 per argument.')
                v=evaluate(key,z,w)
                return api.result({'Real':cast(v.real),'Imaginary':cast(v.imag)})
        api.register(k.lower(),'C - Complex gamma and beta',k+' - '+title,'FNLIB adaptation',
                     'Both real parts must be positive.' if beta else 'Modulus at most 100. Check poles at nonpositive integers.',fields,handle)
