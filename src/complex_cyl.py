'''Restricted complex cylinder and Airy interfaces following netlib.org/amos.
Power series, connection formulas and decimal guard digits, no external runtime.
'''
from decimal import Decimal as D,localcontext
import cmath,math
import numpy as np

OPS={'BESJ':'Bessel J','BESY':'Bessel Y','BESI':'Modified I','BESK':'Modified K',
     'BESH':'Hankel','AIRY':'Airy Ai','BIRY':'Airy Bi'}
NAMES=[p+k for p in 'CZ' for k in OPS]
PI=D('3.14159265358979323846264338327950288419716939937510582097494459230781640628620899')
ZERO=(D(0),D(0))
ONE=(D(1),D(0))
B=[(1,6),(-1,30),(1,42),(-1,30),(5,66),(-691,2730),(7,6),(-3617,510),
   (43867,798),(-174611,330),(854513,138),(-236364091,2730),(8553103,6),
   (-23749461029,870),(8615841276005,14322),(-7709321041217,510),
   (2577687858367,6),(-26315271553053477373,1919190)]

def add(z,w):return z[0]+w[0],z[1]+w[1]
def mul(z,w):return z[0]*w[0]-z[1]*w[1],z[1]*w[0]+z[0]*w[1]
def scale(z,v):return z[0]*v,z[1]*v
def mag(z):return max(abs(z[0]),abs(z[1]))
def native(z):return complex(float(z[0]),float(z[1]))

def phase(theta):
    t=theta.remainder_near(2*PI)
    term=out=ONE
    for i in range(1,130):
        term=scale((-term[1],term[0]),t/i)
        out=add(out,term)
        if mag(term)<D('1e-74'):break
    return out

def angle(x,y,r):
    if not y:return PI if x<0 else D(0)
    t=abs(y)/(r+abs(x))
    for _ in range(4):t=t/(1+(1+t*t).sqrt())
    term=out=t
    for i in range(1,42):
        term*=-t*t
        out+=term/(2*i+1)
    out*=32
    if x<0:out=PI-out
    return out if y>0 else -out

def reciprocal_gamma(x):
    # Shift the real gamma argument before the Stirling expansion.
    prod=D(1)
    while x<128:
        prod*=x
        x+=1
    lg=(x-D('.5'))*x.ln()-x+(2*PI).ln()/2
    for i,(num,den) in enumerate(B,1):
        lg+=D(num)/(den*2*i*(2*i-1)*x**(2*i-1))
    return prod*(-lg).exp()

def cylinder(z,nu,op,kind):
    r=(z[0]**2+z[1]**2).sqrt()
    if not r:
        if op not in ('BESJ','BESI'):raise ValueError('This function is singular at zero.')
        return ONE if nu==0 else ZERO
    modified=op in ('BESI','BESK')
    arg=angle(*z,r)
    log=(r/2).ln()
    step=scale(mul(z,z),D('.25') if modified else D('-.25'))
    def series(v):
        term=scale(phase(v*arg),(v*log).exp()*reciprocal_gamma(1+v))
        total=term
        for j in range(1,181):
            term=scale(mul(term,step),1/(j*(v+j)))
            total=add(total,term)
            if j>32 and mag(term)<D('1e-68')*mag(total):return total
        return total
    if op in ('BESJ','BESI'):return series(nu)
    def connected(v):
        c,s=phase(PI*v)
        pos,neg=series(v),series(-v)
        if modified:return scale(add(neg,scale(pos,-1)),PI/(2*s))
        y=scale(add(scale(pos,c),scale(neg,-1)),1/s)
        if op=='BESY':return y
        return add(pos,scale((-y[1],y[0]),3-2*kind))
    if abs(nu-nu.to_integral_value())<D("1e-35"):
        nu=nu.to_integral_value()
        h=D('1e-20')
        return scale(add(connected(nu+h),connected(nu-h)),D('.5'))
    return connected(nu)

def airy(z,bi,deriv):
    # y'' = z y gives a three-index coefficient recurrence.
    third=D(1)/3
    a=reciprocal_gamma(2*third)/D(3)**(2*third)
    b=-reciprocal_gamma(third)/D(3)**third
    if bi:a,b=a*D(3).sqrt(),-b*D(3).sqrt()
    co=[a,b,D(0)]
    for i in range(3,270):co.append(co[i-3]/(i*(i-1)))
    out=ZERO
    for j in range(len(co)-1,deriv-1,-1):
        out=add(mul(out,z),(co[j]*(j if deriv else 1),D(0)))
    return out

def run(api,k,p):
    op=k[1:]
    T=np.float32 if k[0]=='C' else np.float64
    def cast(x):return api.real(T(api.real(x)))
    x,y=cast(p['re']),cast(p['im'])
    z=complex(x,y or 0.)
    scaled=api.integer(p['kode'],1,2)==2
    isairy=op in ('AIRY','BIRY')
    if abs(z)>(10 if isairy else 12):raise ValueError('Use modulus up to 10 for Airy or 12 for Bessel and Hankel.')
    dz=D(x),D(y)
    if isairy:
        val=native(airy(dz,op=='BIRY',api.integer(p['derivative'],0,1)))
        if scaled:
            t=2*z*cmath.sqrt(z)/3
            val*=cmath.exp(t if op=='AIRY' else -abs(t.real))
        return api.result({'Real':cast(val.real),'Imaginary':cast(val.imag)})
    start=cast(p['start'])
    count=api.integer(p['count'],1,16)
    if start<0 or start>25-count:raise ValueError('All orders must lie in [0,24].')
    if 0<abs(z)<float(T(1e-4)):raise ValueError('Use zero or modulus at least 0.0001.')
    kind=api.integer(p.get('kind',1),1,2)
    exponent={'BESJ':-abs(y),'BESY':-abs(y),'BESI':-abs(x),'BESK':z,'BESH':-1j*z*(3-2*kind)}[op]
    rows=[]
    for j in range(count):
        nu=D(start)+j
        val=native(cylinder(dz,nu,op,kind))
        if scaled:val*=cmath.exp(exponent)
        rows.append([float(nu),cast(val.real),cast(val.imag),abs(val)])
    return api.result({'Terms':count,'Scaled':scaled},['Order','Real','Imaginary','Magnitude'],rows,
                      api.line([r[0] for r in rows],[r[3] for r in rows],'Order','Magnitude') if count>1 else None)

def register(api):
    for k in NAMES:
        fields=[api.F('re','Real part',1),api.F('im','Imaginary part',.5),api.F('kode','1 ordinary, 2 scaled',1)]
        if k[1:] in ('AIRY','BIRY'):fields.append(api.F('derivative','0 function, 1 derivative',0))
        else:
            fields.extend([api.F('start','Starting order',0),api.F('count','Terms',4)])
            if k.endswith('H'):fields.append(api.F('kind','Hankel kind 1 or 2',1))
        def handle(p,key=k):
            with localcontext() as ctx,np.errstate(over='raise',invalid='raise'):
                ctx.prec=78
                return run(api,key,p)
        api.register(k.lower(),'C - Complex Bessel and Airy',k+' - '+OPS[k[1:]],'AMOS functional adaptation',
                     'Principal argument in (-pi, pi]. Restricted to moderate arguments.',fields,handle)
