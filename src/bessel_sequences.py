'''Real-order SLATEC-compatible sequences with reduced domains.
Schlaefli seeds (DLMF 10.9.6-7), power series, Miller and forward recurrences.
'''
import math as m
import numpy as np

MAP={p+op:op for p in ('','D') for op in ('BESJ','BESY','BESI','BESK','BESKS','BSKIN')}
MAP.update(BESKES='BESKES',DBSKES='BESKES')
NAMES=list(MAP)
G,W=np.polynomial.legendre.leggauss(24)

def grid(end,n):
    h=end/(2*n)
    return ((2*np.arange(n)[:,None]+1+G)*h).ravel(),np.tile(W*h,n)

def tailgrid(x):
    end=m.acosh(1+100/x)
    return grid(end,max(4,m.ceil(2*end)))

def jy_seeds(x,fraction,kind):
    theta,w=grid(m.pi,4+int(x/5))
    t,v=tailgrid(x)
    for nu in (fraction,fraction+1):
        phase=x*np.sin(theta)-nu*theta
        decay=-x*np.sinh(t)
        if kind=='BESJ':
            sine=0. if fraction==0 else m.sin(m.pi*nu)
            yield (w@np.cos(phase)-sine*(v@np.exp(decay-nu*t)))/m.pi
        else:
            yield (w@np.sin(phase)-v@(np.exp(decay+nu*t)+m.cos(m.pi*nu)*np.exp(decay-nu*t)))/m.pi

def series(nu,x,modified,scaled):
    if not x:return float(nu==0)
    term=m.exp(nu*m.log(x/2)-m.lgamma(nu+1))
    terms=[term]
    for j in range(1,1100):
        term*=((1 if modified else -1)*x*x/4)/(j*(nu+j))
        terms.append(term)
        if j>x/2 and abs(term)<=1e-17*max(abs(t) for t in terms):break
    else:raise ValueError('Series did not converge.')
    return m.fsum(terms)*(m.exp(-x) if scaled else 1)

def imod(nu,x,scaled):
    if x<500:return series(nu,x,True,scaled)
    # Center the positive series at its largest term to avoid overflow.
    k=int((m.hypot(nu,x)-nu)/2)
    lead=(nu+2*k)*m.log(x/2)-m.lgamma(k+1)-m.lgamma(k+nu+1)-(x if scaled else 0)
    if lead>709:raise ValueError('Use scaled I (kode 2).')
    terms=[1.]
    v=1.
    for j in range(k,0,-1):
        v*=4*j*(j+nu)/(x*x)
        terms.append(v)
        if v<1e-18:break
    v=1.
    for j in range(k+1,k+1000):
        v*=x*x/(4*j*(j+nu))
        terms.append(v)
        if v<1e-18:break
    return m.exp(lead)*m.fsum(terms)

def sequence(kind,x,start,count,scaled):
    step=1 if count>0 else -1
    orders=[start+step*j for j in range(abs(count))]
    if kind=='BESI':return orders,[imod(nu,x,scaled) for nu in orders]
    if kind=='BESJ' and x<=5:return orders,[series(nu,x,False,False) for nu in orders]
    if kind=='BSKIN' and x==0:
        return orders,[m.sqrt(m.pi)*m.exp(m.lgamma(n/2)-m.lgamma((n+1)/2))/2 for n in orders]
    if kind in ('BESK','BESKS','BESKES','BSKIN'):
        t,w=tailgrid(x)
        base=-2*x*np.sinh(t/2)**2
        if kind=='BSKIN':
            return orders,[w@np.exp(base-(0 if scaled else x)-n*np.log(np.cosh(t))) for n in orders]
        def seed(nu):
            return .5*(w@(np.exp(base+nu*t)+np.exp(base-nu*t)))
        if kind=='BESK':
            skip=int(start)
            first=start-skip
        else:skip,first=0,start
        values=[seed(first),seed(first+step)]
        for j in range(1,skip+len(orders)-1):
            values.append(values[-2]+step*2*(first+step*j)/x*values[-1])
        selected=values[skip:skip+len(orders)]
        if not scaled:selected=[v*m.exp(-x) if x<700 else m.exp(m.log(v)-x) for v in selected]
        return orders,selected
    skip=int(start)
    frac=start-skip
    stop=skip+len(orders)
    a,b=jy_seeds(x,frac,kind)
    if kind=='BESY':
        values=[a,b]
        for j in range(1,stop-1):values.append(2*(frac+j)/x*values[-1]-values[-2])
    else:
        top=max(stop,int(x))+48
        values=np.zeros(top+2)
        values[top]=1.
        for j in range(top,0,-1):
            values[j-1]=2*(frac+j)/x*values[j]-values[j+1]
            if abs(values[j-1])>1e140:values[j-1:]*=1e-140
        i=int(abs(b)>abs(a))
        values=(values/values[i])*(b if i else a)
    return orders,values[skip:stop]

def calculate(api,p,kind,T):
    x=api.real(T(api.real(p['x'])))
    start=api.real(T(api.real(p['start'])))
    signed=kind in ('BESKS','BESKES')
    n=api.integer(p['count'],-32 if signed else 1,32)
    if n==0:raise ValueError('Choose a nonzero count.')
    if signed:
        if not -1<start<1:raise ValueError('Initial order must be strictly between -1 and 1.')
    elif not 0<=start<=32:raise ValueError('Use initial order 0 to 32.')
    if kind=='BSKIN':start=api.integer(start,0,32)
    limit=100 if kind in ('BESJ','BESY') else 1000
    if x==0:
        if kind not in ('BESJ','BESI') and not (kind=='BSKIN' and start>0):
            raise ValueError('This order requires positive x.')
    elif not float(T(1e-5))<=x<=limit:raise ValueError('Positive x must be between 1e-5 and '+str(limit)+'.')
    scaled=kind=='BESKES' or api.integer(p.get('kode',1),1,2)==2
    with np.errstate(over='raise',invalid='raise',under='ignore'):
        orders,values=sequence(kind,x,start,n,scaled)
        values=np.asarray(values,dtype=T)
        if not np.isfinite(values).all():raise ValueError('Result exceeds precision. Reduce the order or use scaling.')
    return api.result({'Terms':abs(n),'Scaled':scaled,'Zero entries':int(sum(values==0))},
                      ['Order','Value'],list(zip(orders,values)),api.line(orders,values,'Order','Value') if abs(n)>1 else None)

def register(api):
    for name,kind in MAP.items():
        fields=[api.F('x','Argument x',2),api.F('start','Initial order',0),api.F('count','Signed count' if kind in ('BESKS','BESKES') else 'Count',5)]
        if kind in ('BESK','BESI','BSKIN'):fields.append(api.F('kode','1 ordinary, 2 exponentially scaled',1))
        title={'BESJ':'Bessel J','BESY':'Bessel Y','BESI':'Modified I','BESK':'Modified K','BESKS':'Fractional K','BESKES':'Scaled fractional K','BSKIN':'Bickley Ki'}[kind]
        def handle(p,k=kind,t=np.float64 if name.startswith('D') else np.float32):
            try:return calculate(api,p,k,t)
            except (OverflowError,FloatingPointError) as exc:raise ValueError('Overflow. Try double precision, scaled output or a smaller order.') from exc
        api.register(name.lower(),'C - Bessel sequences',name+' - '+title,'SLATEC adaptation',
                     'Fixed x. Plot against order. Use up to 32 terms.',fields,handle)
