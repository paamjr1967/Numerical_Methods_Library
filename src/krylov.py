"""Reduced SLAP sparse solvers. All stopping checks use the original system."""
import numpy as np
from sparse import columns,mv,diagonal

OPS=dict(BCG='BiCG',SDBCG='Diagonal BiCG',CGS='Conjugate gradient squared',
 SDCGS='Diagonal CGS',GMRES='Restarted GMRES',SDGMR='Diagonal GMRES',
 OMN='Orthomin',SDOMN='Diagonal Orthomin',SJAC='Jacobi',SGS='Gauss-Seidel',
 SLI='Lower triangular solve',SLI2='Lower triangular substitution')
NAMES=[p+k for p in 'SD' for k in OPS]

def lower(a,b,d):
    """Forward substitution with column storage."""
    i,j,v=a
    x=b.copy()
    for col in range(len(x)):
        x[col]/=d[col]
        lo,hi=np.searchsorted(j,[col,col+1])
        rows=i[lo:hi]
        mask=rows>col
        x[rows[mask]]-=x[col]*v[lo:hi][mask]
    return x

def solve(op,a,b,tol,limit,memory=12):
    n=len(b)
    diag=diagonal(a,n)
    if op.startswith('S') and np.any(diag==0): raise ValueError('A nonzero diagonal is required.')
    if op.startswith('SLI'):
        if np.any(a[0]<a[1]): raise ValueError('Supply lower triangular entries only.')
        return lower(a,b,diag),[],'Direct solve'
    if not 0<tol<1: raise ValueError('Use 0 < tolerance < 1.')
    scaled=op.startswith('SD') or op=='SJAC'
    def pre(x): return x/diag if scaled else x
    def mat(x): return pre(mv(a,x))
    def norm(x): return float(np.linalg.norm(x.astype(float)))
    x=np.zeros_like(b)
    den=norm(b)
    if not den: return x,[0.],'Tolerance met'
    h=[1.]
    r=pre(b).copy()
    shadow=r.copy()
    history=[]
    status='Iteration limit'
    for k in range(limit):
        if op.endswith('BCG'):
            rho=shadow@r
            if not rho: status='BiCG breakdown'; break
            p=r.copy() if k==0 else r+(rho/old)*p
            q=shadow.copy() if k==0 else shadow+(rho/old)*q
            w=mat(p)
            div=q@w
            if not div: status='BiCG zero pivot'; break
            alpha=rho/div
            x+=alpha*p
            r-=alpha*w
            shadow-=alpha*mv(a,pre(q),True)
            old=rho
        elif op.endswith('CGS'):
            rho=shadow@r
            if not rho: status='CGS breakdown'; break
            if k:
                beta=rho/old
                u=r+beta*q
                p=u+beta*(q+beta*p)
            else: u=p=r.copy()
            w=mat(p)
            div=shadow@w
            if not div: status='CGS zero pivot'; break
            alpha=rho/div
            q=u-alpha*w
            x+=alpha*(u+q)
            r-=alpha*mat(u+q)
            old=rho
        elif op in ('GMRES','SDGMR'):
            size=min(memory,n)
            j=k%size
            if j==0:
                base=x.copy()
                v=pre(b-mv(a,base))
                length=norm(v)
                if not length: status='Arnoldi breakdown'; break
                basis=[v/length]
                H=np.zeros((size+1,size),dtype=b.dtype)
                target=np.zeros(size+1,dtype=b.dtype)
                target[0]=length
            w=mat(basis[j])
            for i in range(j+1):
                H[i,j]=w@basis[i]
                w-=H[i,j]*basis[i]
            H[j+1,j]=norm(w)
            coef=np.linalg.lstsq(H[:j+2,:j+1],target[:j+2],rcond=None)[0]
            x=base+np.column_stack(basis)@coef
            if H[j+1,j]!=0: basis.append(w/H[j+1,j])
            else: status='Arnoldi breakdown'
        elif op.endswith('OMN'):
            p=pre(b-mv(a,x))
            w=mat(p)
            for u,v,d in history:
                beta=(w@v)/d
                p-=beta*u
                w-=beta*v
            div=w@w
            if not div: status='Orthomin breakdown'; break
            x+=((r@w)/div)*p
            r=pre(b-mv(a,x))
            history.append((p,w,div))
            history=history[-memory:]
        else:
            diff=b-mv(a,x)
            x+=lower(a,diff,diag) if op=='SGS' else pre(diff)
        h.append(norm(b-mv(a,x))/den)
        if h[-1]<=tol: status='Tolerance met'; break
        if status=='Arnoldi breakdown': break
        if h[-1]>1e12: status='Divergence detected'; break
    return x,h,status

def register(api):
    for name in NAMES:
        op=name[1:]
        tri=op.startswith('SLI')
        data=[[1,1,4],[2,1,-2],[2,2,5],[3,2,1],[3,3,3]]
        if not tri: data.extend([[1,2,1],[2,3,-1]])
        fields=[api.F('n','Order',3),api.T('entries','Sparse coordinates',data,['Row','Column','Value']),
                api.T('rhs','Right side',[[4],[8],[11]] if tri else [[6],[5],[11]],['b'])]
        if not tri: fields.extend([api.F('tol','Relative tolerance',1e-5 if name[0]=='S' else 1e-10),api.F('limit','Maximum iterations',100)])
        if op in ('GMRES','SDGMR','OMN','SDOMN'): fields.append(api.F('memory','Restart length' if 'GM' in op else 'Retained directions',8))
        def handle(p,op=op,T=np.float64 if name.startswith('D') else np.float32):
            with np.errstate(over='raise',divide='raise',invalid='raise'):
                n=api.integer(p['n'],1,4096)
                a=columns(api.matrix(p['entries'],4096,3),n,T)
                b=api.matrix(p['rhs'],4096,1).astype(T).ravel()
                if len(b)!=n: raise ValueError('Match vector length to n.')
                x,h,status=solve(op,a,b,api.real(p.get('tol',.001)),api.integer(p.get('limit',1),1,1000),
                                 api.integer(p.get('memory',8),1,32))
                info={'Status':status,'Residual infinity norm':max(abs(b-mv(a,x)))}
                if h: info.update({'Iterations':len(h)-1,'Relative residual':h[-1]})
                return api.result(info,['Index','Solution'],[[i+1,v] for i,v in enumerate(x)],
                   api.line(range(len(h)),h,'Iteration','Relative residual') if len(h)>1 else None)
        api.register(name.lower(),'D · Sparse systems',name+' · '+OPS[op],'SLATEC SLAP · '+('double' if name.startswith('D') else 'single'),
          'One-based coordinates. '+('Lower triangle only.' if tri else 'Enter all nonzeros and inspect the stop reason.'),fields,handle)
