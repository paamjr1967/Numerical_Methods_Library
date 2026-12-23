"""Dense real LINPACK, MINPACK and SLATEC driver adaptations."""
import math
import numpy as np
from extra_lin import triangular,compact
from linpack import gefa,gesl,pofa,posl

OPS=dict(QRDC='Pivoted Householder QR',QRFAC='QR with column norms',
 QRSL='Full-rank least squares',GEFS='General solve with conditioning',
 POFS='Positive definite solve with conditioning',PODI='Positive definite inverse and determinant',
 PPDI='Packed positive definite inverse and determinant',PBDI='Band determinant',
 GEIR='General solution accuracy check',POIR='Positive definite accuracy check',ENORM='Scaled Euclidean norm')
MAP={p+op:op for p in 'SD' for op in ('QRDC','QRSL','GEFS','POFS','PODI','PPDI','PBDI')}
MAP.update(QRFAC='QRFAC',DQRFAC='QRFAC',SGEIR='GEIR',SPOIR='POIR',ENORM='ENORM',DENORM='ENORM')
NAMES=list(MAP)

def norm(x):
    """Accumulate small and large components separately from intermediate squares."""
    T=x.dtype.type
    low=T(3.834e-20)
    high=T(1.304e19/len(x))
    v=abs(x)
    parts=[v[v<=low],v[(v>low)&(v<high)],v[v>=high]]
    result=0.
    for j,u in enumerate(parts):
        scale=T(1) if j==1 else u.max(initial=0)
        if scale:
            z=u/scale
            result=math.hypot(result,float(scale)*math.sqrt(float(z@z)))
    return T(result)

def qr(a,pivot=True):
    """Return economic Q, R and original column indices such that A[:,p] = Q R."""
    m,n=a.shape
    r=a.copy()
    q=np.eye(m,dtype=a.dtype)
    p=np.arange(n)
    for j in range(min(m,n)):
        if pivot:
            k=max(range(j,n),key=lambda i:norm(r[j:,i]))
            r[:,[j,k]]=r[:,[k,j]]
            p[[j,k]]=p[[k,j]]
        u=r[j:,j].copy()
        size=norm(u)
        if not size: continue
        if u[0]<0: size=-size
        u/=size
        u[0]+=1
        tail=r[j:,j+1:]
        tail-=np.outer(u,(u@tail)/u[0])
        q[:,j:]-=np.outer((q[:,j:]@u)/u[0],u)
        r[j,j]=-size
        r[j+1:,j]=0
    return q[:,:min(m,n)],r[:min(m,n)],p

def least(a,b):
    """Solve a full column rank problem by QR and undo column pivoting."""
    m,n=a.shape
    if m<n: raise ValueError('At least as many observations as unknowns are required.')
    q,r,p=qr(a)
    diag=abs(r.diagonal())
    cutoff=np.finfo(a.dtype).eps*max(m,n)*max(diag)
    if min(diag)<=cutoff: raise ValueError('Numerical rank deficiency. Remove dependent columns.')
    x=np.empty(n,dtype=a.dtype)
    x[p]=triangular(r,q.T@b)
    return x

def system(a,b,op):
    """Return x and diagnostic estimates. IR computes a single correction for error assessment."""
    if op.startswith('PO'):
        r=pofa(a)
        def solve(y): return posl(r,y)
    else:
        lu,p=gefa(a)
        def solve(y): return gesl(lu,p,y)
    x=solve(b)
    eps=np.finfo(a.dtype).eps
    res=a.astype(float)@x.astype(float)-b
    info={'Residual infinity norm':max(abs(res))}
    if op.endswith('IR'):
        delta=solve(res.astype(a.dtype))
        rel=float(sum(abs(delta)))/float(sum(abs(x))) if x.any() else 0.
        info['Relative correction']=rel
        err=max(eps,rel)
    else:
        eye=np.eye(len(a),dtype=a.dtype)
        invnorm=max(float(np.sum(abs(solve(col)),dtype=float)) for col in eye)
        rcond=(1./invnorm)/float(np.max(np.sum(abs(a),axis=0,dtype=float)))
        info['Reciprocal condition (1-norm)']=rcond
        err=eps/rcond if rcond else math.inf
    info['Estimated reliable digits']=max(0,int(-math.log10(err))) if math.isfinite(err) else 0
    return x,info

def positive(a,op,width):
    """Return determinant mantissa, exponent and optionally unpacked inverse."""
    n=len(a)
    if op=='PBDI':
        diag=compact(a,width)[-1]
    else:
        if op=='PPDI':
            r=np.zeros_like(a)
            r.T[np.tril_indices(n)]=compact(a).ravel()
        else: r=pofa(a)
        diag=r.diagonal()
    mant,e=1.,0
    for t in diag:
        v=float(t)
        if not 0<v<math.inf: raise ValueError('Invalid Cholesky factor.')
        while v<1: v*=10; e-=2
        while v>=10: v/=10; e+=2
        mant*=v*v
        while mant>=10: mant/=10; e+=1
    if op=='PBDI': return mant,e,None
    ri=triangular(r,np.eye(n,dtype=a.dtype))
    return mant,e,ri@ri.T

def register(api):
    for name,op in MAP.items():
        solve=op in ('GEFS','POFS','GEIR','POIR','QRSL')
        fields=[api.A]
        desc='Enter a full symmetric positive definite matrix.'
        if solve:
            ls=op=='QRSL'
            sample=[[1,0,1],[1,1,3],[1,2,5],[1,3,7]] if ls else [[4,1,6],[1,3,7]]
            fields=[api.T('aug','Augmented table [A | b]',sample,['A1','A2','b'])]
            desc='One observation per row. Include a column of ones for an intercept.' if ls else 'Enter [A | b]. '+(desc if op.startswith('PO') else 'Use nonsingular A.')
        elif op=='ENORM':
            fields=[api.T('v','Vector',[[3],[4]],['x'])]
            desc='One component per row.'
        elif op.startswith('QR'):
            fields.append(api.F('pivot','Column pivoting (0 no, 1 yes)',1))
            desc='Enter rectangular A. Each row of output describes one permuted column.'
        elif op=='PBDI': fields.append(api.F('width','Superdiagonals',1))
        def handle(p,name=name,op=op,solve=solve):
            T=np.float64 if name.startswith('D') else np.float32
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                if op=='ENORM': return api.result({'Norm':norm(api.matrix(p['v'],4096,1).astype(T).ravel())})
                data=api.matrix(p['aug' if solve else 'A'],128,129 if solve else 128).astype(T)
                a=data[:,:-1] if solve else data
                m,n=a.shape
                if not n: raise ValueError('Missing matrix columns.')
                if op.startswith('QR'):
                    if solve:
                        x=least(a,data[:,-1])
                        residual=data[:,-1]-a@x
                        plot=api.line(range(1,m+1),residual,'Observation','Residual') if m>1 else None
                        return api.result({'Residual 2-norm':norm(residual),'Observations':m},['Column','Coefficient'],[[i+1,v] for i,v in enumerate(x)],plot)
                    q,r,ix=qr(a,api.integer(p['pivot'],0,1))
                    labels=['Original column','Norm']+['R'+str(i+1) for i in range(len(r))]+['Q'+str(i+1) for i in range(m)]
                    rows=[[j+1,norm(a[:,j]),*r[:,i],*(q[:,i].tolist() if i<len(r) else [None]*m)] for i,j in enumerate(ix)]
                    return api.result({'Q columns':len(r),'Reconstruction max error':abs(q@r-a[:,ix]).max()},labels,rows)
                if n!=m: raise ValueError('The coefficient matrix must be square.')
                if op.startswith('P') and not np.array_equal(a,a.T): raise ValueError('Symmetric A required.')
                if solve:
                    x,info=system(a,data[:,-1],op)
                    return api.result(info,['Index','Solution'],[[i+1,v] for i,v in enumerate(x)])
                v,e,r=positive(a,op,api.integer(p.get('width',0),0,n-1))
                info={'Determinant mantissa':v,'Power of ten':e}
                if r is None: return api.result(info)
                if op=='PPDI': return api.result(info,['Packed inverse'],r.T[np.tril_indices(n)].reshape(-1,1).tolist())
                return api.result(info,[str(i+1) for i in range(n)],r.tolist())
        api.register(name.lower(),'D · QR and linear systems',name+' · '+OPS[op],'SLATEC · '+('double' if name.startswith('D') else 'single'),desc,fields,handle)
