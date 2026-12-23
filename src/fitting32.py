'''Small least-squares drivers adapted to interactive SLATEC inputs.
Use orthogonal reduction, SVD rank decisions and exhaustive active faces.
'''
from itertools import product
import numpy as np

PAIRS=[('SBOLS','DBOLS','Box constraints'),('SBOCLS','DBOCLS','Bounds and equalities'),
 ('LSEI','DLSEI','Equalities and inequalities'),('WNNLS','DWNNLS','Partial nonnegativity'),
 ('SGLSS','DGLSS','Least squares'),('LLSIA','DLLSIA','Rank-sensitive least squares'),
 ('ULSIA','DULSIA','Underdetermined minimum norm'),('HFTI','DHFTI','Rank threshold'),
 ('SCOV','DCOV','Parameter covariance'),('BNDACC','DBNDAC','Accumulate band rows'),
 ('BNDSOL','DBNDSL','Solve band fit')]
NAMES=[name for pair in PAIRS for name in pair[:2]]

def face(a,b,e,f,tol):
    n=a.shape[1]
    if not len(e):return np.linalg.lstsq(a,b,rcond=tol)[0]
    u,s,vt=np.linalg.svd(e,full_matrices=True)
    rank=int(np.sum(s>s[0]*tol))
    x=vt[:rank].T@((u[:,:rank].T@f)/s[:rank])
    if np.max(abs(e@x-f))>tol*max(1.,np.max(abs(f))):return None
    z=vt[rank:].T
    if z.shape[1]:x+=z@np.linalg.lstsq(a@z,b-a@x,rcond=tol)[0]
    return x

def constrained(a,b,e,f,g,h,groups,tol):
    # Enumerate each distinct combination of potentially binding constraints.
    # A minimizer is stationary on the affine hull of its active face.
    n=a.shape[1]
    best=None
    score=np.inf
    tried=0
    for choice in product(*groups):
        idx=[i for i in choice if i>=0]
        if len(idx)>n:continue
        tried+=1
        x=face(a,b,np.vstack((e,g[idx])),np.r_[f,h[idx]],tol)
        if x is None:continue
        err=max(0.,max(h-g@x,default=0.),max(abs(e@x-f),default=0.))
        if np.any(g@x<h-tol*np.maximum(1.,abs(h))) or np.any(abs(e@x-f)>tol*np.maximum(1.,abs(f))):continue
        r=np.linalg.norm(a@x-b)
        if r<score:
            best=(x,err)
            score=r
    if best is None:raise ValueError('No feasible solution at working tolerance. Review constraints and units.')
    return best[0],best[1],tried

def accumulate(data,width):
    # Incremental rotations reduce [A b] without forming normal equations.
    n=data.shape[1]-1
    r=np.zeros((n+1,n+1))
    for line in data:
        v=line.copy()
        indices=np.flatnonzero(v[:-1])
        if len(indices) and indices[-1]-indices[0]>=width:raise ValueError('A row exceeds the declared band width.')
        for j in range(n+1):
            if not v[j]:continue
            norm=np.hypot(r[j,j],v[j])
            c,s=r[j,j]/norm,v[j]/norm
            old=r[j,j:].copy()
            r[j,j:]=c*old+s*v[j:]
            v[j:]=-s*old+c*v[j:]
    return r

def run(api,p,k,T):
    def grid(key):
        return api.matrix(p[key],max_rows=256,max_cols=65).astype(T).astype(float)
    data=grid('aug')
    a,b=data[:,:-1],data[:,-1]
    m,n=a.shape
    if n<1:raise ValueError('Enter coefficients followed by one response column.')
    eps=float(np.finfo(T).eps)
    tol=eps*max(m,n)
    summary={}
    if k<4:
        if n>6 or m>96:raise ValueError('Use at most six variables and 96 observations.')
        e=np.empty((0,n))
        f=np.empty(0)
        g,h,groups=[],[],[]
        if k in (1,2,3):
            eq=grid('B')
            if eq.shape[1]!=n+1 or len(eq)>12:raise ValueError('Use up to 12 equality rows, each ending with the target.')
            e,f=eq[:,:-1],eq[:,-1]
        if k in (0,1):
            bounds=grid('bounds')
            if bounds.shape!=(n,3):raise ValueError('Enter one bounds row per variable.')
            for i,(mode,lo,hi) in enumerate(bounds):
                mode=api.integer(mode,0,3)
                if mode==3 and lo>hi:raise ValueError('Lower bound exceeds upper bound.')
                opts=[-1]
                for bit,sign,val in ((1,1,lo),(2,-1,hi)):
                    if mode&bit:
                        opts.append(len(h))
                        g.append(np.eye(n)[i]*sign)
                        h.append(sign*val)
                groups.append(opts)
        elif k==2:
            ge=grid('C')
            if ge.shape[1]!=n+1 or len(ge)>9:raise ValueError('Use up to nine inequality rows, each ending with a lower target.')
            g,h=ge[:,:-1],ge[:,-1]
            groups=[[-1,i] for i in range(len(h))]
        else:
            free=api.integer(p['free'],0,n)
            g=np.eye(n)[free:]
            h=np.zeros(n-free)
            groups=[[-1,i] for i in range(len(h))]
        g=np.asarray(g).reshape(-1,n)
        h=np.asarray(h)
        x,err,count=constrained(a,b,e,f,g,h,groups,1e-10)
        summary={'Faces examined':count,'Maximum violation':err}
    elif k in (9,10):
        width=api.integer(p['width'],1,n)
        r=accumulate(data,width)
        if k==9:
            return api.result({'Variables':n,'Rows processed':m},['R'+str(i+1) for i in range(n)]+['Response'],r.astype(T).tolist())
        x,_,rank,_=np.linalg.lstsq(r[:n,:n],r[:n,n],rcond=tol)
        summary={'Rank':int(rank)}
    else:
        if k==6 and m>=n:raise ValueError('Use fewer equations than unknowns.')
        if k==5 and m<n:raise ValueError('Use at least as many equations as unknowns.')
        q,r=np.linalg.qr(a,mode='reduced')
        u,s,vt=np.linalg.svd(r,full_matrices=False)
        cutoff=s[0]*tol
        if k in (5,6,7):
            absolute=api.real(p['atol'])
            relative=api.real(p.get('rtol',0.))
            if min(absolute,relative)<0:raise ValueError('Use nonnegative rank tolerances.')
            cutoff=max(cutoff,absolute+relative*s[0])
        rank=int(sum(s>cutoff))
        summary={'Rank':rank,'Singular value cutoff':cutoff}
        if k==8:
            if m<=n or rank<n:raise ValueError('Covariance requires full column rank and positive residual degrees of freedom.')
            variance=float(b@b)/(m-n)
            w=vt.T/s
            cov=variance*(w@w.T)
            summary.update({'Degrees of freedom':m-n,'Residual variance':variance})
            return api.result(summary,['Parameter '+str(i+1) for i in range(n)],cov.astype(T).tolist())
        x=vt[:rank].T@((u[:,:rank].T@(q.T@b))/s[:rank])
    summary.update({'Residual norm':np.linalg.norm(a@x-b),'Solution norm':np.linalg.norm(x)})
    return api.result(summary,['Variable','Estimate'],[[i+1,T(v)] for i,v in enumerate(x)])

def register(api):
    for k,(single,double,title) in enumerate(PAIRS):
        data=[[1,0,1],[1,1,2],[1,2,3]]
        if k==6:data=[[1,1,2]]
        if k==8:data=[[1,0,1],[1,1,-2],[1,2,1]]
        fields=[api.T('aug','Jacobian and residual' if k==8 else 'Coefficients and response',data,['A1','A2','b'])]
        if k in (0,1):fields.append(api.T('bounds','Bounds per variable',[[3,0,2],[3,0,2]],['Mode','Lower','Upper']))
        if k in (1,2,3):fields.append(api.T('B','Equalities, target last',[[1,1,2]],['E1','E2','f']))
        if k==2:fields.append(api.T('C','Greater than or equal, target last',[[1,0,0]],['G1','G2','h']))
        if k==3:fields.append(api.F('free','Leading unrestricted variables',0))
        if k in (5,6,7):fields.append(api.F('atol','Absolute rank threshold',0))
        if k in (5,6):fields.append(api.F('rtol','Relative rank threshold',0))
        if k in (9,10):fields.append(api.F('width','Maximum coefficient span per row',2))
        for field in fields:
            if field['key'] in ('aug','B','C'):
                field['pairLabels']={'aug':['J','Residual'] if k==8 else ['A','b'],'B':['E','f'],'C':['G','h']}[field['key']]
        for name,T in [(single,np.float32),(double,np.float64)]:
            def handle(p,index=k,cast=T):
                with np.errstate(over='raise',divide='raise',invalid='raise'):return run(api,p,index,cast)
            hint='Modes 0 free, 1 lower, 2 upper, 3 both.' if k<2 else 'The last column is the target or residual.'
            api.register(name.lower(),'K - Linear least squares',name+' - '+title,'SLATEC adaptation',hint,fields,handle)
