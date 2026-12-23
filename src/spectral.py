"""Real symmetric EISPACK adaptations. Use double arithmetic, explicit column transforms."""
import math
import numpy as np
from linpack import pofa
from extra_lin import triangular

OPS=dict(PYTHAG='Scaled hypotenuse',TRED2='Householder tridiagonal reduction',
 IMTQL1='Tridiagonal eigenvalues',IMTQL2='Tridiagonal eigenpairs',
 RS='Real symmetric eigensystem',SSIEV='Symmetric spectrum and vectors',
 REDUC='Reduce A x = lambda B x',REDUC2='Reduce product eigenproblem',
 REBAK='Back-transform with inverse transpose',REBAKB='Back-transform with lower factor',
 RSG='A x = lambda B x',RSGAB='A B x = lambda x',RSGBA='B A x = lambda x')
NAMES=list(OPS)

def pythag(a,b):
    """Stable Euclidean norm of a real pair."""
    q,p=sorted([abs(float(a)),abs(float(b))])
    if not math.isfinite(p) or not math.isfinite(q): raise ValueError('Finite arguments required.')
    for _ in range(20):
        if not q: break
        r=(q/p)**2
        if 4+r==4: break
        s=r/(4+r)
        p+=p*(2*s)
        q*=s
    return p

def tred(a):
    """Return tridiagonal T and orthogonal Q with T = Q.T A Q."""
    n=len(a)
    t=a.copy()
    q=np.eye(n)
    for i in range(n-1,1,-1):
        u=t[:i,i].copy()
        scale=max(abs(u))
        if not scale: continue
        u/=scale
        g=-math.copysign(math.sqrt(u@u),u[-1])
        u[-1]-=g
        u/=math.sqrt(u@u)
        block=t[:i,:i]
        v=2*(block@u)
        v-=(u@v)*u
        block-=np.outer(u,v)+np.outer(v,u)
        t[i,:i]=t[:i,i]=0
        t[i,i-1]=t[i-1,i]=g*scale
        q[:,:i]-=np.outer(2*(q[:,:i]@u),u)
    return t,q

def imtql(t,z):
    """Implicit QL with Wilkinson shifts. z is an optional initial transform."""
    n=len(t)
    d=t.diagonal().copy()
    e=np.r_[t.diagonal(-1),0.]
    for l in range(n):
        for it in range(31):
            m=l
            while m<n-1:
                test=abs(d[m])+abs(d[m+1])
                if test+abs(e[m])==test: break
                m+=1
            if m==l: break
            if it==30: raise ValueError('QL iteration limit reached.')
            g=(d[l+1]-d[l])/(2*e[l])
            g=d[m]-d[l]+e[l]/(g+math.copysign(pythag(g,1),g))
            s=c=1.
            p=0.
            for i in reversed(range(l,m)):
                f,b=s*e[i],c*e[i]
                r=pythag(f,g)
                e[i+1]=r
                if not r:
                    d[i+1]-=p
                    break
                s,c=f/r,g/r
                g=d[i+1]-p
                r=(d[i]-g)*s+2*c*b
                p=s*r
                d[i+1]=g+p
                g=c*r-b
                if z is not None:
                    u,v=z[:,i].copy(),z[:,i+1].copy()
                    z[:,i],z[:,i+1]=c*u-s*v,s*u+c*v
            else:
                d[l]-=p
                e[l]=g
            e[m]=0
    ix=np.argsort(d)
    return d[ix],None if z is None else z[:,ix]

def reduce_pair(a,r,product):
    """With B=R.T R, form R A R.T or inv(R.T) A inv(R)."""
    if product: c=r@a@r.T
    else: c=triangular(r.T,triangular(r.T,a).T)
    return c*.5+c.T*.5

def back(r,z,ba):
    return r.T@z if ba else triangular(r,z)

def solve(a,op,b=None):
    """Return ordered eigenvalues, column vectors and equation residuals."""
    n=len(a)
    c=a
    if b is not None:
        r=pofa(b)
        c=reduce_pair(a,r,op!='RSG')
    scale=np.max(abs(c)) or 1.
    if op.startswith('IMT'):
        if np.triu(c,2).any(): raise ValueError('Tridiagonal input required.')
        t,q=c/scale,np.eye(n)
    else: t,q=tred(c/scale)
    d,z=imtql(t,None if op=='IMTQL1' else q)
    d*=scale
    if z is None: return d,None,None
    if b is not None: z=back(r,z,op=='RSGBA')
    lhs=a@(b@z) if op=='RSGAB' else b@(a@z) if op=='RSGBA' else a@z
    rhs=(b@z if op=='RSG' else z)*d
    return d,z,np.max(abs(lhs-rhs),axis=0)

def register(api):
    for op,title in OPS.items():
        pair=op.startswith(('REDUC','REBAK','RSG'))
        fields=[api.A]
        if pair:
            if op.startswith('REBAK'): fields=[api.T('A','Reduced vectors (one per column)',[[1,0],[0,1]],['1','2'])]
            fields.append(api.T('B','Positive definite B',[[2,0],[0,1]],['1','2']))
        if op=='PYTHAG': fields=[api.F('a','First length',3),api.F('b','Second length',4)]
        def handle(p,op=op,pair=pair):
            if op=='PYTHAG': return api.result({'Length':pythag(api.real(p['a']),api.real(p['b']))})
            a=api.matrix(p['A'],96,96)
            n=len(a)
            if not op.startswith('REBAK') and not np.array_equal(a,a.T): raise ValueError('Enter a symmetric square A.')
            b=api.matrix(p['B'],96,96) if pair else None
            if pair and (b.shape!=(n,n) or not np.array_equal(b,b.T)): raise ValueError('B must be symmetric with matching order.')
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                cols=[str(i+1) for i in range(n)]
                if op=='TRED2':
                    t,q=tred(a)
                    return api.result({},['Diagonal','Lower (first 0)']+['Q'+j for j in cols],np.column_stack((t.diagonal(),np.r_[0,t.diagonal(-1)],q)).tolist())
                if op.startswith(('REDUC','REBAK')):
                    r=pofa(b)
                    v=reduce_pair(a,r,op=='REDUC2') if op.startswith('REDUC') else back(r,a,op=='REBAKB')
                    return api.result({},[str(j+1) for j in range(v.shape[1])],v.tolist())
                d,z,res=solve(a,op,b)
                if z is None: return api.result({},['Eigenvalue'],d[:,None].tolist())
                return api.result({'Largest absolute residual':max(res)},['Eigenvalue','Residual inf']+['x'+j for j in cols],np.column_stack((d,res,z.T)).tolist())
        desc='Each eigenpair occupies one row. Residual uses the infinity norm.'
        if op=='PYTHAG': desc='Scaled square root of the sum of squares.'
        if op.startswith('IMT'): desc='Enter a full symmetric tridiagonal matrix.'
        if op.startswith('RE'): desc='Enter the original symmetric positive definite B. Its factor is computed internally.'
        if op=='TRED2': desc='Outputs the diagonal, lower diagonal and orthogonal Q.'
        api.register(op.lower(),'D · Symmetric eigenproblems',op+' · '+title,'SLATEC / EISPACK · double arithmetic',desc,fields,handle)
