'''Reduced real interfaces to Fullerton FNLIB functions.
Python adaptations use standard trig, a local power series and digamma quadrature.
'''
import math as m
import numpy as np
from integral_fn import e1
from advanced_fn import psi

PAIRS=[('ALI','DLI','Logarithmic integral'),('COT','DCOT','Cotangent'),
       ('R9ATN1','D9ATN1','Arctangent remainder'),
       ('POCH','DPOCH','Pochhammer ratio'),('POCH1','DPOCH1','Relative Pochhammer')]
NAMES=[name for pair in PAIRS for name in pair[:2]]
nodes,weights=np.polynomial.legendre.leggauss(16)

def poch(a,x,relative):
    '''Positive gamma arguments only. Average psi avoids cancellation near x=0.'''
    if not (1e-12<=a<=1e6 and 1e-12<=a+x<=1e6):
        raise ValueError('Both a and a+x must be between 1e-12 and 1e6.')
    if x==0:return psi(a) if relative else 1.
    if abs(x)<=0.5*a:
        mean=m.fsum(w*psi(a+x*(1+t)/2) for t,w in zip(nodes,weights))/2
        d=x*mean
        if relative and abs(d)<1e-16:return mean
    else:
        d=m.lgamma(a+x)-m.lgamma(a)
    if d>709:raise ValueError('Gamma ratio exceeds the working range.')
    return m.expm1(d)/x if relative else m.exp(d)

def scalar(op,x,a=None):
    if op=='ALI':
        if x<0 or x==1:raise ValueError('Require x >= 0 and x unequal to 1.')
        return 0. if x==0 else -e1(-m.log(x))
    if op=='COT':
        if x==0 or abs(x)>1e8:raise ValueError('Require nonzero radians within +/-1e8.')
        return 1/m.tan(x)
    if op=='R9ATN1':
        if abs(x)<=.5:
            return -m.fsum((-x*x)**i/(2*i+3) for i in range(30))
        return (m.atan(x)/x-1)/x/x
    return poch(a,x,op=='POCH1')

def register(api):
    for op,double,title in PAIRS:
        fields=[api.F('x','x (radians)' if op=='COT' else 'x',.5)]
        if op.startswith('POCH'):fields.insert(0,api.F('a','Base a',2))
        hint={'ALI':'Principal value for x > 1. Exclude x = 1 and negative inputs.',
              'COT':'Avoid multiples of pi. Use radians.',
              'R9ATN1':'(atan(x) - x) / x^3 with limit -1/3.'}.get(op,
              'Both a and a+x must lie in [1e-12, 1e6].')
        for name,T in [(op,np.float32),(double,np.float64)]:
            def handle(params,k=op,cast=T):
                with np.errstate(over='raise',invalid='raise'):
                    args={key:api.real(cast(api.real(v))) for key,v in params.items()}
                    return api.result({'Value':cast(scalar(k,**args))})
            api.register(name.lower(),'C - Real special functions',name+' - '+title,
                'FNLIB adaptation - '+('single I/O' if name==op else 'double'),hint,fields,handle)
