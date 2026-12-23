'''QUADPACK adaptations. Patterson tables from netlib.org/quadpack/dqng.f.
Modified moments from dqmomo.f and dqc25c.f. Shared adaptive controller.
'''
import math,json
from pathlib import Path
import numpy as np
from oscillatory import coeff,GRID
from quad import integrate

DATA={k:np.array(v) for k,v in json.loads(Path(__file__).with_name('patterson.json').read_text()).items()}
OPS={'QNG':'Nested Patterson quadrature','QMOMO':'Endpoint moments','QC25C':'Cauchy panel',
     'QC25S':'Weighted panel','QAWC':'Cauchy principal value','QAWCE':'Principal value with panels',
     'QAWS':'Endpoint singularities','QAWSE':'Endpoint weights with panels'}
NAMES=[p+k for p in ('','D') for k in OPS]

def patterson(f,a,b,atol,rtol,eps):
    mid=a/2+b/2
    h=b/2-a/2
    center=f(mid)
    def pairs(key):
        return np.array([[f(float(mid+h*x)),f(float(mid-h*x))] for x in DATA[key]],float)
    samples=pairs('x1')
    prev=DATA['w10']@samples.sum(axis=1)
    for n,key in [('21','x2'),('43','x3'),('87','x4')]:
        samples=np.vstack((samples,pairs(key)))
        w=np.r_[DATA['w'+n+'a'],DATA['w'+n+'b']]
        raw=w[:-1]@samples.sum(axis=1)+w[-1]*center
        if n=='21':
            ab=h*(w[:-1]@abs(samples).sum(axis=1)+w[-1]*abs(center))
            dev=h*(w[:-1]@abs(samples-raw/2).sum(axis=1)+w[-1]*abs(center-raw/2))
        err=abs(h*(raw-prev))
        if dev and err:err=dev*min(1.,200*err/dev)**1.5
        err=max(err,50*eps*ab)
        if err<=max(atol,rtol*abs(h*raw)):break
        prev=raw
    return h*raw,err,int(n)

def moments(p,right=False):
    k=2**(p+1)
    m=np.empty(25)
    g=np.empty(25)
    m[0]=k/(p+1)
    m[1]=m[0]*p/(p+2)
    g[0]=-m[0]/(p+1)
    g[1]=-2*k/(p+2)**2-g[0]
    for j in range(2,25):
        den=(j-1)*(j+p+1)
        t=j*(j-p-2)
        m[j]=-(k+t*m[j-1])/den
        g[j]=-(t*g[j-1]-j*m[j-1]+(j-1)*m[j])/den
    if right:
        m[1::2]*=-1
        g[1::2]*=-1
    return m,g

def panel(f,l,r,a,b,c,alpha,beta,mode):
    h=(r-l)/2
    mid=l+h
    def left(x):return (x-a)**alpha*(math.log(x-a) if mode in (2,4) else 1.)
    def right(x):return (b-x)**beta*(math.log(b-x) if mode in (3,4) else 1.)
    if c is not None and abs(c-mid)<1.1*h:
        u=(c-mid)/h
        m=np.empty(25)
        m[0]=math.log(abs(r-c))-math.log(abs(l-c))
        m[1]=2+u*m[0]
        for j in range(2,25):
            m[j]=2*u*m[j-1]-m[j-2]-(4/((j-1)**2-1) if j%2 else 0.)
        weight=lambda x:1.
    elif c is None and (l==a or r==b):
        atleft=l==a
        p=alpha if atleft else beta
        m,g=moments(p,not atleft)
        if mode in ((2,4) if atleft else (3,4)):m=math.log(r-l)*m+g
        m*=h**(1+p)
        weight=right if atleft else left
    else:
        w=(lambda x:1/(x-c)) if c is not None else (lambda x:left(x)*right(x))
        val,err,_,_=integrate('DQK15W',f,l,r,weight=w)
        return val,err,15
    nodes=mid+h*GRID
    nodes[0],nodes[-1]=r,l
    y=np.array([f(float(x))*weight(float(x)) for x in nodes],float)
    v=coeff(y)@m
    return v,abs(v-coeff(y[::2])@m[:13]),25

def run(api,p,k,T):
    eps=np.finfo(T).eps
    real=lambda key:api.real(T(api.real(p[key])))
    alpha,beta=(real('alpha'),real('beta')) if 'alpha' in p else (0.,0.)
    if not (-1<alpha<=20 and -1<beta<=20):raise ValueError('Exponents must exceed -1 and be at most 20.')
    if k=='QMOMO':
        return api.result({'Degrees':25},['Degree','RI','RJ','RG','RH'],
          [[i,*map(T,row)] for i,row in enumerate(zip(*[moments(alpha)[0],moments(beta,True)[0],moments(alpha)[1],moments(beta,True)[1]]))])
    a,b=real('a'),real('b')
    if not a<b or not math.isfinite(b-a):raise ValueError('Use increasing finite bounds.')
    f=api.f_from(p)
    c=real('c') if 'c' in p else None
    if c in (a,b):raise ValueError('The pole must not coincide with an endpoint.')
    mode=api.integer(p.get('mode',1),1,4)
    atol,rtol=real('atol'),real('rtol')
    if min(atol,rtol)<0 or max(atol,rtol)==0:raise ValueError('Use nonnegative tolerances with at least one positive.')
    def summary(v,e,n):
        return {'Integral':T(v),'Estimated error':e,'Evaluations':n,'Tolerance met':bool(e<=max(atol,rtol*abs(v)))}
    if k=='QNG':return api.result(summary(*patterson(f,a,b,atol,rtol,eps)))
    def piece(l,r):
        if not l<l+(r-l)/2<r:raise ValueError('Panel too narrow. Rescale the interval.')
        v,e,n=panel(f,l,r,a,b,c,alpha,beta,mode)
        return l,r,v,max(e,10*eps*abs(v)),n
    if k=='QC25S':
        l,r=real('l'),real('r')
        if not a<=l<r<=b or (l==a and r==b):raise ValueError('Choose a subinterval touching at most one endpoint.')
        parts=[piece(l,r)]
    elif c is None:
        mid=a+(b-a)/2
        parts=[piece(a,mid),piece(mid,b)]
    else:parts=[piece(a,b)]
    limit=api.integer(p['limit'],2,256) if 'limit' in p else 1
    calls=sum(t[4] for t in parts)
    while True:
        info=summary(math.fsum(t[2] for t in parts),math.fsum(t[3] for t in parts),calls)
        if info['Tolerance met'] or len(parts)>=limit:break
        j=max(range(len(parts)),key=lambda i:parts[i][3])
        l,r=parts[j][:2]
        mid=l+(r-l)/2
        if c is not None and l<c<r:
            mid=(c+r)/2 if c<=mid else (l+c)/2
            if mid==c:break
        if not l<mid<r:break
        sub=[piece(l,mid),piece(mid,r)]
        calls+=sum(t[4] for t in sub)
        parts[j:j+1]=sub
    info['Panels']=len(parts)
    if k.endswith('E'):return api.result(info,['Left','Right','Integral','Error','Calls'],parts)
    return api.result(info)

def register(api):
    for name in NAMES:
        k=name.removeprefix('D')
        single=not name.startswith('D')
        fields=[] if k=='QMOMO' else [api.expression('x' if k in ('QAWC','QAWCE','QC25C') else '1')]+api.pair(0,1)
        if k in ('QAWC','QAWCE','QC25C'):fields.append(api.F('c','Pole c',.5))
        if k in ('QMOMO','QAWS','QAWSE','QC25S'):
            fields.extend([api.F('alpha','Left exponent',-.5),api.F('beta','Right exponent',0)])
            if k!='QMOMO':fields.append(api.F('mode','1 powers, 2 left log, 3 right log, 4 both logs',1))
            if k=='QC25S':fields.extend([api.F('l','Panel start',0),api.F('r','Panel end',.5)])
        if k!='QMOMO':
            tol=1e-5 if single else 1e-9
            fields.extend([api.F('atol','Absolute tolerance',tol),api.F('rtol','Relative tolerance',tol)])
        if k.startswith('QAW'):fields.append(api.F('limit','Panel limit',64))
        def handle(p,op=k,T=np.float32 if single else np.float64):
            with np.errstate(over='raise',invalid='raise',divide='raise'):return run(api,p,op,T)
        api.register(name.lower(),'H - Weighted quadrature',name+' - '+OPS[k],'QUADPACK adaptation',
                     'Enter only the smooth factor. The selected weight is applied automatically.',fields,handle)
