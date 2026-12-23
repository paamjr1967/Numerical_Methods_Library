"""Reduced QUADPACK Fourier integrals. Recompute modified Chebyshev moments."""
from functools import lru_cache
import math
import heapq
import numpy as np
from numpy.polynomial import chebyshev as ch
from quad import integrate
from extrapolate import epsilon,adaptive

OPS=dict(QCHEB='Chebyshev coefficients',QC25F='One oscillatory panel',
 QAWO='Finite Fourier integral',QAWOE='Finite Fourier integral with panels',
 QAWF='Fourier tail',QAWFE='Fourier tail with cycles')
NAMES=[p+k for p in ('','D') for k in OPS]
GRID=np.cos(np.pi*np.arange(25)/24)
GX,GW=np.polynomial.legendre.leggauss(64)
GV=ch.chebvander(GX,24)

def coeff(y):
    """Lobatto values from right to left, raw endpoints."""
    n=len(y)-1
    u=y.copy()
    u[::n]*=.5
    v=(2/n)*(np.cos(np.pi/n*np.outer(np.arange(n+1),np.arange(n+1)))@u)
    v[::n]*=.5
    return v

@lru_cache(maxsize=256)
def moments(w):
    """Integrate T_j(s) exp(i*w*s) on [-1,1]."""
    if abs(w)<=40: return (GW*np.exp(1j*w*GX))@GV
    c=np.eye(25)
    out=np.zeros(25,complex)
    e=np.exp(1j*w)
    scale=1/(1j*w)
    for _ in range(25):
        out+=scale*(e*ch.chebval(1,c)-e.conjugate()*ch.chebval(-1,c))
        c=ch.chebder(c,axis=0)
        scale*=-1/(1j*w)
    return out

def panel(f,l,r,w,sine,T):
    mid=l/2+r/2
    h=r/2-l/2
    if abs(w*h)<=2:
        trig=math.sin if sine else math.cos
        v,err,ab,_=integrate('DQK15W',f,l,r,weight=lambda x:trig(w*x))
        return float(T(v)),max(float(err),float(ab)*10*np.finfo(T).eps),15
    y=np.array([f(float(x)) for x in mid+h*GRID],float)
    a,b=coeff(y),coeff(y[::2])
    m=moments(float(w*h))
    phase=h*np.exp(1j*w*mid)
    z=phase*(a@m)
    diff=a@m-b@m[:13]
    err=abs(phase)*abs(diff)+10*np.finfo(T).eps*abs(h)*sum(abs(a))
    return float(T(z.imag if sine else z.real)),float(err),25

def finite(f,l,r,w,sine,T,atol,rtol,limit):
    def part(a,b):
        v,e,n=panel(f,a,b,w,sine,T)
        return -e,a,b,v,n
    heap=[part(l,r)]
    calls=heap[0][-1]
    status='Panel limit reached'
    while True:
        val=math.fsum(x[3] for x in heap)
        err=-math.fsum(x[0] for x in heap)
        if err<=max(atol,rtol*abs(val)):
            status='Tolerance met'
            break
        if len(heap)>=limit: break
        _,a,b,_,_=heap[0]
        mid=a/2+b/2
        if mid in (a,b):
            status='Interval below resolution'
            break
        p,q=part(a,mid),part(mid,b)
        calls+=p[-1]+q[-1]
        heapq.heapreplace(heap,p)
        heapq.heappush(heap,q)
    return val,err,calls,status,[[a,b,v,-e] for e,a,b,v,_ in sorted(heap,key=lambda t:t[1])]

def tail(f,a,w,sine,T,tol,limit,cycles):
    if w==0:
        if sine: return 0.,0.,0,'Zero sine weight',[]
        info,_=adaptive(f,0,1,[],1,a,tol,0,limit,T)
        return info['Integral'],info['Estimated error'],info['Evaluations'],info['Status'],[]
    length=(2*int(abs(w))+1)*math.pi/abs(w)
    rows=[]
    sums=[]
    accel=[]
    calls=0
    failed=False
    status='Cycle limit reached'
    for k in range(cycles):
        l,r=a+k*length,a+(k+1)*length
        value,e,n,flag,_=finite(f,l,r,w,sine,T,tol*.1*.9**k,0,limit)
        failed|=flag!='Tolerance met'
        calls+=n
        rows.append([l,r,value,e,flag])
        total=math.fsum(row[2] for row in rows)
        sums.append(total)
        base=math.fsum(row[3] for row in rows)
        err=base+50*abs(value)
        if k>=5 and err<=tol:
            status='Tolerance met'
            break
        if k>=2:
            v=epsilon(sums,float(np.finfo(T).eps))
            accel.append(v)
            if k>=5 and all(abs(b[2])<abs(c[2]) for b,c in zip(rows[-3:],rows[-4:-1])):
                est=base+sum(abs(v-u) for u in accel[-4:-1])
                if est<=tol and est<err:
                    total,err,status=v,est,'Extrapolated tolerance met'
                    break
    if failed: status='One or more cycles did not meet tolerance'
    return total,err,calls,status,rows

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        T=np.float64 if name.startswith('D') else np.float32
        F=api.F
        infinite=op.startswith('QAWF')
        fields=[api.expression('exp(-x)' if op!='QCHEB' else 'x^2'),F('a','Lower bound',0)]
        if not infinite: fields.append(F('b','Upper bound',1))
        if op!='QCHEB': fields.extend([F('w','Angular frequency',10),F('sine','Weight (0 cosine, 1 sine)',0)])
        if op.startswith('QAW'):
            fields.extend([F('atol','Absolute tolerance',1e-9 if name.startswith('D') else 1e-4),F('limit','Panels per interval',64)])
            fields.append(F('cycles','Cycle limit',32) if infinite else F('rtol','Relative tolerance',1e-8 if name.startswith('D') else 1e-4))
        def handle(p,T=T,op=op,infinite=infinite):
            f=api.f_from(p)
            l=api.real(p['a'])
            r=api.real(p.get('b',1))
            if op=='QCHEB':
                y=np.array([f(x) for x in (r/2+l/2)+(r/2-l/2)*GRID],float)
                a,b=coeff(y).astype(T),coeff(y[::2]).astype(T)
                return api.result({},['Degree','Series 24','Series 12'],[[i,x,b[i] if i<=12 else None] for i,x in enumerate(a)])
            w=api.real(p['w'])
            sine=api.integer(p['sine'],0,1)
            if abs(w)>1e8: raise ValueError('Use frequency magnitude up to 1e8.')
            if op=='QC25F':
                v,e,n=panel(f,l,r,w,sine,T)
                return api.result({'Integral':v,'Estimated error':e,'Evaluations':n})
            tol=api.real(p['atol'])
            rel=api.real(p.get('rtol',0))
            limit=api.integer(p['limit'],1,256)
            if tol<=0 or rel<0: raise ValueError('Use positive absolute and nonnegative relative tolerance.')
            if infinite: v,e,n,status,rows=tail(f,l,w,sine,T,tol,limit,api.integer(p['cycles'],6,64))
            else: v,e,n,status,rows=finite(f,l,r,w,sine,T,tol,rel,limit)
            summary={'Status':status,'Integral':v,'Estimated error':e,'Evaluations':n,'Cycles' if infinite else 'Panels':len(rows)}
            labels=['Left','Right','Contribution','Estimated error']+(['Status'] if infinite else [])
            return api.result(summary,labels,rows) if op.endswith('E') else api.result(summary)
        api.register(name.lower(),'H · Oscillatory integration',name+' · '+OPS[op],'SLATEC QUADPACK · '+('double' if T==np.float64 else 'single totals'),
            'Enter the amplitude f(x) without the sine or cosine factor. Use radians.' if op!='QCHEB' else 'Interpolate f at 25 cosine-spaced nodes.',fields,handle)
