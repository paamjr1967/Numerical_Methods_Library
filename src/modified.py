'''Modified Givens transformations and exact binary dot accumulators.'''
import math,re
from fractions import Fraction
import numpy as np

NAMES=['SROTM','DROTM','SROTMG','DROTMG','DQDOTI','DQDOTA']

def generate(d1,d2,x,y):
    # Netlib BLAS ROTMG with explicit matrix entries throughout scaling.
    zero=(0.,0.,0.,[-1,0.,0.,0.,0.])
    if d1<0:return zero
    if d2==0 or y==0:return d1,d2,x,[-2,1.,0.,0.,1.]
    p1,p2=d1*x,d2*y
    q1,q2=p1*x,p2*y
    if not all(map(math.isfinite,(q1,q2))) or p2==0 or q2==0:
        raise ValueError('Rescale inputs to avoid overflow or underflow.')
    if abs(q1)>abs(q2):
        flag=0
        h11=h22=1.
        h21,h12=-y/x,p2/p1
        u=1-h12*h21
        if u<=0:return zero
        d1,d2,x=d1/u,d2/u,x*u
    else:
        if q2<0:return zero
        flag=1
        h21,h12=-1.,1.
        h11,h22=p1/p2,x/y
        u=1+h11*h22
        d1,d2,x=d2/u,d1/u,y*u
    gamma=4096.
    for i in range(2):
        d=(d1,d2)[i]
        if not math.isfinite(d):raise ValueError('Rescale the diagonal weights.')
        while d and not gamma**-2<abs(d)<gamma**2:
            flag=-1
            scale=gamma if abs(d)>=gamma**2 else 1/gamma
            d/=scale**2
            if i==0:x,h11,h12=x*scale,h11*scale,h12*scale
            else:h21,h22=h21*scale,h22*scale
        if i==0:d1=d
        else:d2=d
    return d1,d2,x,[flag,h11,h21,h12,h22]

def run(api,k,p):
    T=np.float32 if k.startswith('S') else np.float64
    if k.endswith('G'):
        a,b,x,h=generate(*(api.real(T(api.real(p[key]))) for key in ('d1','d2','x','y')))
        return api.result({'Updated d1':T(a),'Updated d2':T(b),'Updated x':T(x)},
                          ['Flag','h11','h21','h12','h22'],[[h[0],*map(T,h[1:])]])
    data=api.matrix(p['pairs'])
    if data.shape[1]!=2:raise ValueError('Supply two columns.')
    if k.startswith('DQ'):
        total=Fraction(api.real(p['bias']))
        if k=='DQDOTA':
            token=str(p['qc']).strip()
            if not re.fullmatch(r'[+-]?[0-9]{1,1600}(/[1-9][0-9]{0,799})?',token):
                raise ValueError('Paste an integer or numerator/positive denominator from QC.')
            prior=Fraction(token)
            den=prior.denominator
            if den & (den-1) or den.bit_length()>2149:
                raise ValueError('Use the exact QC returned by a previous calculation.')
            total+=prior
        for x,y in data.tolist():total+=Fraction(x)*Fraction(y)
        try:value=float(total)
        except OverflowError:raise ValueError('The sum exceeds double precision range.')
        return api.result({'Value':value,'QC':str(total)})
    h=api.matrix(p['params'])
    if h.shape!=(1,5):raise ValueError('Enter one row of five parameters.')
    flag=api.integer(h[0,0],-2,1)
    _,a,b,c,d=h[0].astype(T)
    if flag==-2:a,b,c,d=1,0,0,1
    if flag==0:a=d=1
    if flag==1:b,c=-1,1
    out=data.astype(T)@np.array([[a,b],[c,d]],dtype=T)
    return api.result({'Pairs':len(out)},['New x','New y'],out.tolist())

def register(api):
    for k in NAMES:
        fields=[api.T('pairs','Paired vectors',[[3,4],[1,2]],['x','y'])]
        if k.endswith('G'):
            title='Generate modified rotation'
            fields=[api.F(key,key,val) for key,val in zip(('d1','d2','x','y'),(1,1,3,4))]
            tip='Copy the result row into ROTM in the same precision.'
        elif k.endswith('M'):
            title='Apply modified rotation'
            fields.append(api.T('params','Rotation parameters',[[1,.75,-1,1,.75]],['Flag','h11','h21','h12','h22']))
            tip='One pair per row. Enter the five parameters in BLAS order.'
        else:
            title='Start extended dot product' if k.endswith('I') else 'Continue extended dot product'
            fields.append(api.F('bias','Offset',0))
            if k.endswith('A'):fields.append(api.field('qc','Previous QC fraction','0','labels'))
            tip='QC preserves the exact sum of the binary inputs.'
        def handle(p,key=k):
            with np.errstate(over='raise',invalid='raise',divide='raise'):return run(api,key,p)
        api.register(k.lower(),'D - Rotations and accumulation',k+' - '+title,'SLATEC adaptation',tip,fields,handle)
