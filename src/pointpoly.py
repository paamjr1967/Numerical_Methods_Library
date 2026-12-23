'''Reduced SLATEC polynomial interfaces. Rebuild the workspace from samples.'''
import math
import numpy as np
from numpy.polynomial import Polynomial

PAIRS=[('POLINT','DPLINT','Newton interpolation'),('POLCOF','DPOLCF','Interpolation coefficients'),
       ('POLYVL','DPOLVL','Interpolant derivatives'),('POLFIT','DPOLFT','Weighted least squares'),
       ('PCOEF','DPCOEF','Fit coefficients'),('PVALUE','DP1VLU','Fit derivatives')]
NAMES=[k for pair in PAIRS for k in pair[:2]]

def interpolate(x,y):
    if len(np.unique(x))!=len(x):raise ValueError('Interpolation requires distinct x values.')
    c=y.copy()
    for j in range(1,len(x)):
        c[j:]=(c[j:]-c[j-1:-1])/(x[j:]-x[:-j])
    def build(center):
        q=Polynomial([c[-1]])
        for i in range(len(c)-2,-1,-1):
            q=q*Polynomial([center-x[i],1])+c[i]
        return q
    def evaluate(t):
        v=np.full_like(t,c[-1])
        for i in range(len(c)-2,-1,-1):v=v*(t-x[i])+c[i]
        return v
    return c,build,evaluate

def weighted(x,y,w,degree):
    if np.any(w<=0):raise ValueError('All weights must be positive.')
    if len(np.unique(x))<=degree:raise ValueError('Need more distinct x values than the degree.')
    center=x.min()/2+x.max()/2
    scale=max(abs(x-center)) or 1.
    t=(x-center)/scale
    # Orthogonal basis on the observed nodes using the discrete weighted inner product.
    u=np.ones_like(t)
    prev=np.zeros_like(t)
    basis=Polynomial([1.])
    old=Polynomial([0.])
    fit=Polynomial([0.])
    last=1.
    for j in range(degree+1):
        norm=np.dot(w*u,u)
        if norm<=0:raise ValueError('Numerical rank loss. Reduce the degree.')
        fit=fit+basis*(np.dot(w*u,y)/norm)
        if j==degree:break
        alpha=np.dot(w*u,u*t)/norm
        beta=norm/last if j else 0.
        prev,u=u,(t-alpha)*u-beta*prev
        old,basis=basis,Polynomial([-alpha,1])*basis-beta*old
        last=norm
    return lambda z:fit(Polynomial([(z-center)/scale,1/scale])),lambda v:fit((v-center)/scale)

def select(x,y,w,limit,eps):
    # Critical-value approximations from Netlib DPOLFT, lines 132-136.
    coeff=[(-13.08685,-2.4648165,-3.3846535,-1.2973162),
           (-3.3381146,-1.7812271,-3.2578406,-1.6589279),
           (-1.6282703,-1.3152745,-3.2640179,-1.9829776)]
    n=len(x)
    if eps==0:return limit,'Fixed degree'
    if eps<0 and limit>=n-1:raise ValueError('F testing requires at least two more rows than the maximum degree.')
    if len(np.unique(x))<=limit:raise ValueError('Reduce the maximum degree for repeated nodes.')
    df=n-limit-1
    idx=(0 if df>=10 else 1 if df>=5 else 2) if eps<=-.55 else (0 if eps>=-.03 else 1 if eps>=-.07 else 2)
    a,b,c,d=coeff[idx]
    saved=fail=0
    for j in range(limit+1):
        _,evaluate=weighted(x,y,w,j)
        rss=float(np.dot(w,(y-evaluate(x))**2))
        if eps>0:
            if math.sqrt(rss/n)<=eps:return j,'Target met'
        else:
            if rss==0:return j,'Exact fit'
            if j:
                df=n-j-1
                critical=(((c*df+b)*df+a)/((d*df+1)*df))**2
                if (previous-rss)*df/rss>=critical:saved,fail=j,0
                else:fail+=1
                if fail>=3:return saved,'Three consecutive F tests failed'
            previous=rss
    return (limit,'Target missed') if eps>0 else (saved,'F test reached degree cap')

def run(api,p,k,T):
    with np.errstate(over='raise',invalid='raise',divide='raise'):
        ls=k>=3
        a=api.matrix(p['data'],max_rows=1024 if ls else 25).astype(T).astype(float)
        if a.shape[1]!=2+int(ls):raise ValueError('Check the number of columns.')
        x,y=a[:,0],a[:,1]
        if ls:
            degree=api.integer(p['degree'],0,min(len(x)-1,12))
            w=a[:,2]
            limit=degree
            if k==3:degree,status=select(x,y,w,limit,api.real(p.get('eps',0)))
            build,evaluate=weighted(x,y,w,degree)
        else:
            degree=len(x)-1
            c,build,evaluate=interpolate(x,y)
        grid=np.linspace(min(x),max(x),161)
        plot=api.line(grid,evaluate(grid)) if min(x)<max(x) else None
        info={'Degree limit':degree}
        if k==0:
            cols=['Order','Node','Newton coefficient']
            rows=[[i,v,T(c[i])] for i,v in enumerate(x)]
        elif k==3:
            info.update({'Degree limit':limit,'Selected degree':degree,'Selection':status})
            fitted=evaluate(x)
            residual=y-fitted
            info['Selection RMS']=T(np.sqrt(np.mean(w*residual**2)))
            info['Weighted RMSE']=T(np.sqrt(np.average(residual**2,weights=w)))
            cols=['x','Observed','Fitted','Residual']
            rows=[[v,b,T(f),T(r)] for v,b,f,r in zip(x,y,fitted,residual)]
        else:
            z=api.real(T(api.real(p['center'])))
            q=build(z)
            info['Center']=z
            derivative=k in (2,5)
            m=api.integer(p['order'],0,degree) if derivative else degree
            cols=['Order','Derivative' if derivative else 'Taylor coefficient']
            rows=[[i,T((q.coef[i] if i<len(q.coef) else 0.)*(math.factorial(i) if derivative else 1))] for i in range(m+1)]
        return api.result(info,cols,rows,plot)

def register(api):
    for k,(single,double,title) in enumerate(PAIRS):
        ls=k>=3
        data=[[0,1],[1,2],[2,5],[3,10]]
        fields=[api.T('data','Measurements',[r+[1] for r in data] if ls else data,['x','y','Weight'] if ls else ['x','y'])]
        if ls:fields.append(api.F('degree','Fit degree',2))
        if k==3:fields.append(api.F('eps','EPS (0 fixed, positive RMS, negative F test)',0))
        if k%3:fields.append(api.F('center','Evaluation point / center',1))
        if k%3==2:fields.append(api.F('order','Highest derivative',2))
        for name,T in [(single,np.float32),(double,np.float64)]:
            api.register(name.lower(),'K - Weighted polynomial fits' if ls else 'E - Polynomial interpolation',
                         name+' - '+title,'SLATEC adaptation, '+('single I/O' if name==single else 'double'),
                         'Positive weights, degree or cap from 0 to 12.' if ls else 'Enter up to 25 distinct nodes.',
                         fields,lambda p,i=k,t=T:run(api,p,i,t))
