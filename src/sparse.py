"""SLAP column operations. Indices in the calculator start at one."""
import numpy as np

OPS={'SMV':'Sparse product','SMTV':'Sparse transpose product','SDI':'Diagonal product',
 'S2Y':'Triads to column storage','S2LT':'Extract lower triangle','SDS':'Inverse diagonal',
 'SD2S':'Inverse diagonal of A A^T','SDSCL':'Symmetric diagonal scaling',
 'CG':'Conjugate gradient','CGN':'Normal equation CG','SDCG':'Diagonally scaled CG','SDCGN':'Scaled normal equation CG'}
NAMES=[p+k for p in 'SD' for k in OPS]

def columns(z,n,T):
    """Merge repeated coordinates. Order by column with its diagonal first."""
    if z.shape[1]!=3 or np.any(z[:,:2]!=np.floor(z[:,:2])) or np.any(z[:,:2]<1) or np.any(z[:,:2]>n):
        raise ValueError('Use row, column, value with indices from 1 to n.')
    d={}
    for i,j,x in z:
        k=(int(i)-1,int(j)-1)
        d[k]=d.get(k,T(0))+T(x)
    keys=sorted((k for k in d if d[k]),key=lambda k:(k[1],k[0]!=k[1],k[0]))
    i=np.array([k[0] for k in keys],int)
    j=np.array([k[1] for k in keys],int)
    return i,j,np.array([d[k] for k in keys],T)

def mv(a,x,trans=False):
    """Apply the sparse matrix or its transpose without forming a dense array."""
    i,j,v=a
    if trans: i,j=j,i
    out=np.zeros_like(x)
    np.add.at(out,i,v*x[j])
    return out

def diagonal(a,n,normal=False):
    i,j,v=a
    d=np.zeros(n,dtype=v.dtype)
    if normal: np.add.at(d,i,v*v)
    else: d[i[i==j]]=v[i==j]
    return d

def cg(a,b,normal,scaled,tol,limit):
    """Return solution, true relative residual history and stop reason."""
    i,j,v=a
    if not normal:
        table=dict(zip(zip(i,j),v))
        if any(table.get((c,r))!=t for (r,c),t in table.items()):
            raise ValueError('CG requires symmetric positive definite A. Enter both halves.')
    diag=diagonal(a,len(b),normal)
    if (scaled or not normal) and np.any(diag<=0): raise ValueError('Nonpositive scaling diagonal.')
    inv=1/diag if scaled else 1
    if tol<=0: raise ValueError('Tolerance must be positive.')
    x=np.zeros_like(b)
    r=b.copy()
    bnorm=float(np.linalg.norm(b.astype(float)))
    hist=[1. if bnorm else 0.]
    status='Iteration limit'
    for k in range(limit):
        if hist[-1]<=tol: break
        z=inv*r
        rho=r@z
        if rho<=0:
            status='Residual breakdown'
            break
        p=z if not k else z+(rho/old)*p
        old=rho
        direction=mv(a,p,True) if normal else p
        q=mv(a,direction)
        den=direction@direction if normal else p@q
        if den<=0:
            status='Nonpositive curvature or breakdown'
            break
        step=rho/den
        x+=step*direction
        r-=step*q
        hist.append(float(np.linalg.norm((b-mv(a,x)).astype(float)))/bnorm)
    if hist[-1]<=tol: status='Tolerance met'
    return x,hist,status

def register(api):
    for name in NAMES:
        op=name[1:]
        solve='CG' in op
        fields=[api.F('n','Matrix order',3),api.T('entries','Nonzero entries',[[1,1,4],[1,2,-1],[2,1,-1],[2,2,4],[2,3,-1],[3,2,-1],[3,3,3]],['Row','Column','Value'])]
        if op=='SDI': fields=[api.T('diag','Diagonal',[[4],[3],[2]],['d'])]
        if solve or op in ('SMV','SMTV','SDI','SDSCL'):
            fields.append(api.T('rhs','Right side' if solve or op=='SDSCL' else 'Input vector',[[2],[4],[7]],['Value']))
        if solve: fields.extend([api.F('tol','Relative tolerance',1e-5 if name[0]=='S' else 1e-10),api.F('limit','Iteration limit',100)])
        def handle(p,op=op,solve=solve,T=np.float64 if name[0]=='D' else np.float32):
            def vector(key): return api.matrix(p[key],4096,1).astype(T).ravel()
            def output(v,info=None,plot=None):
                return api.result(info or {},['Index','Value'],[[i+1,x] for i,x in enumerate(v)],plot)
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                b=vector('rhs') if 'rhs' in p else None
                if op=='SDI':
                    d=vector('diag')
                    if len(d)!=len(b): raise ValueError('Match vector lengths.')
                    return output(d*b)
                n=api.integer(p['n'],1,4096)
                if b is not None and len(b)!=n: raise ValueError('Vector length must equal matrix order.')
                a=columns(api.matrix(p['entries'],4096,3),n,T)
                i,j,v=a
                if op in ('SMV','SMTV'): return output(mv(a,b,op=='SMTV'))
                if solve:
                    x,h,status=cg(a,b,op.endswith('N'),op.startswith('SD'),api.real(p['tol']),api.integer(p['limit'],1,2000))
                    return output(x,{'Status':status,'Iterations':len(h)-1,'Relative residual':h[-1]},
                      api.line(range(len(h)),h,'Iteration','Relative residual') if len(h)>1 else None)
                if op in ('SDS','SD2S'):
                    d=diagonal(a,n,op=='SD2S')
                    if np.any(d==0): raise ValueError('Zero diagonal cannot be inverted.')
                    return output(1/d)
                if op=='S2LT':
                    keep=i>=j
                    i,j,v=i[keep],j[keep],v[keep]
                if op=='SDSCL':
                    d=diagonal(a,n)
                    if np.any(d<=0): raise ValueError('Scaling requires positive diagonal.')
                    d=1/np.sqrt(d)
                    v=v*d[i]*d[j]
                    return api.result({},['Row','Column','Scaled entry','Scaled RHS at row','Scale at row'],
                        [[r+1,c+1,t,b[r]*d[r],d[r]] for r,c,t in zip(i,j,v)])
                ptr=np.r_[1,1+np.cumsum(np.bincount(j,minlength=n))]
                rows=[[k+1,ptr[k] if k<=n else None,i[k]+1 if k<len(v) else None,v[k] if k<len(v) else None] for k in range(max(n+1,len(v)))]
                return api.result({'Nonzeros':len(v)},['Position','Column pointer','Row index','Value'],rows)
        desc='Enter all nonzeros using one-based indices. Duplicate entries are summed.'
        if op=='SDI': desc='Multiply two equal-length columns element by element.'
        if solve: desc+=(' Nonsingular square A required.' if op.endswith('N') else ' Enter both halves of a symmetric positive definite A.')
        api.register(name.lower(),'D · Sparse systems',name+' · '+OPS[op],'SLATEC SLAP · '+('double' if name[0]=='D' else 'single'),desc,fields,handle)
