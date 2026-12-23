'''Real and polynomial zero finders adapted from netlib.org/slatec/src/.'''
import math
import numpy as np

NAMES=['FZERO','DFZERO','CPZERO','RPZERO','CPQR79','RPQR79','CPEVL']

def bracket(api,p,T):
    f=api.f_from(p)
    cast=lambda x:api.real(T(api.real(x)))
    b,c,r,re,ae=[cast(p[k]) for k in ('b','c','r','re','ae')]
    if b==c or min(re,ae)<0:raise ValueError('Use distinct endpoints and nonnegative tolerances.')
    re=max(re,2*float(np.finfo(T).eps))
    rows=[]
    def sample(x):
        v=cast(f(x))
        rows.append([len(rows)+1,x,v])
        return v
    def same(x,y):return (x<0)==(y<0)
    z=r if min(b,c)<r<max(b,c) else c
    fz,fb=sample(z),sample(b)
    if not same(fz,fb) or fz==0 or z==c:c,fc=z,fz
    else:
        fc=sample(c)
        if not same(fz,fc) and fb!=0:b,fb=z,fz
    a,fa=c,fc
    span=abs(b-c)
    peak=max(abs(fb),abs(fc))
    ic=0
    while True:
        if abs(fc)<abs(fb):a,fa,b,fb,c,fc=b,fb,c,fc,b,fb
        mid=(c-b)/2
        tol=re*abs(b)+ae
        if fb==0:flag=2;break
        if abs(mid)<=tol:
            flag=4 if same(fb,fc) else (3 if abs(fb)>peak else 1)
            break
        if len(rows)>=500:flag=5;break
        num,den=(b-a)*fb,fa-fb
        if num<0:num,den=-num,-den
        a,fa=b,fb
        ic+=1
        step=mid
        if ic<4 or 8*abs(mid)<span:
            if ic>=4:ic,span=0,abs(mid)
            if num<=abs(den)*tol and tol>0:step=math.copysign(tol,mid)
            elif den and num<mid*den:step=num/den
        b=cast(b+step)
        if b==a:b=cast(a+mid)
        fb=sample(b)
        if same(fb,fc):c,fc=a,fa
    status=['','Bracket tolerance met','Computed zero','Possible pole','No sign change','Evaluation limit'][flag]
    return api.result({'Estimate':b,'Other endpoint':c,'Residual':fb,'Flag':flag,'Status':status},
                      ['Evaluation','x','f(x)'],rows)

def derivatives(a,z,m):
    # Differentiated Horner recurrence, highest derivative updated first.
    v=[0j]*(m+1)
    for coeff in a:
        for j in range(m,0,-1):v[j]=z*v[j]+j*v[j-1]
        v[0]=z*v[0]+coeff
    return v

def simultaneous(a):
    zeros=0
    while len(a)>1 and a[-1]==0:
        zeros+=1
        a=a[:-1]
    n=len(a)-1
    if not n:return np.zeros(zeros,complex),0,True
    a=a/a[0]
    radius=2*max(abs(v)**(1/j) for j,v in enumerate(a[1:],1))
    z=radius*np.exp(2j*np.pi*(np.arange(n)+.25)/n)
    for step in range(1,25*n+1):
        diff=z[:,None]-z[None,:]
        np.fill_diagonal(diff,1)
        den=np.prod(diff,axis=1)
        if np.any(den==0):break
        delta=np.polyval(a,z)/den
        z-=delta
        if np.all(abs(delta)<=1e-12*(1+abs(z))):
            return np.append(z,np.zeros(zeros)),step,True
    return np.append(z,np.zeros(zeros)),step,False

def poly(api,p,name):
    data=api.matrix(p['coef'],max_rows=33)
    if data.shape[1]!=(2 if name.startswith('C') else 1):raise ValueError('Check coefficient columns.')
    a=np.array([complex(*row) for row in data.tolist()])
    if name=='CPEVL':
        m=api.integer(p['m'],0,len(a)-1)
        z=complex(api.real(p['x']),api.real(p['y']))
        v=derivatives(a,z,m)
        return api.result({'Degree bound':len(a)-1},['Order','Real','Imaginary'],[[i,w.real,w.imag] for i,w in enumerate(v)])
    if len(a)<2 or a[0]==0:raise ValueError('Use degree 1 to 32 and a nonzero leading coefficient.')
    if name.endswith('79'):
        mat=np.eye(len(a)-1,k=-1,dtype=complex)
        mat[0]=-a[1:]/a[0]
        z=np.linalg.eigvals(mat)
        info={'Degree':len(z)}
    else:
        z,it,ok=simultaneous(a)
        info={'Degree':len(z),'Iterations':it,'Step tolerance met':bool(ok)}
    return api.result(info,['Real','Imaginary','Absolute residual'],
                      [[w.real,w.imag,abs(np.polyval(a,w))] for w in z])

def register(api):
    for name in NAMES:
        if name.endswith('FZERO'):
            fields=[api.expression('cos(x)-x'),api.F('b','Endpoint B',0),api.F('c','Endpoint C',1),
                    api.F('r','Trial point',.5),api.F('re','Relative tolerance',1e-10),api.F('ae','Absolute tolerance',1e-10)]
            title='Safeguarded secant'
            tip='Use a continuous function. Inspect the flag and residual.'
        else:
            real=name.startswith('R')
            fields=[api.T('coef','Coefficients, highest power first',[[1],[0],[1]] if real else [[1,0],[0,0],[1,0]],['Real'] if real else ['Real','Imaginary'])]
            title='Companion matrix' if name.endswith('79') else 'Simultaneous polynomial roots'
            tip='Enter every coefficient, including zeros. Check residuals. Degree limit 32.'
            if name=='CPEVL':
                fields.extend([api.F('x','Real part of z',1),api.F('y','Imaginary part of z',1),api.F('m','Highest derivative',2)])
                title='Complex polynomial derivatives'
                tip='Order zero returns the polynomial value.'
        def handle(p,k=name):
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                if k.endswith('FZERO'):return bracket(api,p,np.float32 if k=='FZERO' else np.float64)
                return poly(api,p,k)
        api.register(name.lower(),'F - Root finding',name+' - '+title,'SLATEC adaptation',tip,fields,handle)
