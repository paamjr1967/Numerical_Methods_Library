'''Small band systems. SLATEC NB row storage and LINPACK GB/PB adaptations.'''
import numpy as np
from complex_matrix import read
from conditioning import magnitudes

NAMES=[t+family+job for t in 'SDC' for family in ('GB','NB') for job in
       (('FA','SL','DI') if family=='GB' else ('FA','SL','DI','CO','FS'))]
NAMES+=['SNBIR','CNBIR','CPBFA','CPBSL','CPBDI']
LABEL={'FA':'Factorization','SL':'Solve','DI':'Scaled determinant','CO':'Condition',
       'FS':'Solve and condition','IR':'Iterative refinement'}

def factor(a,l,u,reverse):
    # Keep negative multipliers in place. Swap only the active row segments.
    r=a.copy()
    n=len(a)
    piv=np.arange(n)
    for k in range(n):
        end=min(n,k+l+1)
        stop=min(n,k+l+u+1)
        score=magnitudes(r[k:end,k])
        j=end-1-int(np.argmax(score[::-1])) if reverse else k+int(np.argmax(score))
        piv[k]=j
        if r[j,k]==0:return r,piv,k+1
        r[[k,j],k:stop]=r[[j,k],k:stop]
        r[k+1:end,k]/=-r[k,k]
        r[k+1:end,k+1:stop]+=np.outer(r[k+1:end,k],r[k,k+1:stop])
    return r,piv,0

def solve(r,piv,l,u,b):
    x=b.astype(r.dtype,copy=True)
    n=len(x)
    for k,j in enumerate(piv):
        x[[k,j]]=x[[j,k]]
        end=min(n,k+l+1)
        x[k+1:end]+=r[k+1:end,k,None]*x[k]
    for k in reversed(range(n)):
        end=min(n,k+l+u+1)
        x[k]=(x[k]-r[k,k+1:end]@x[k+1:end])/r[k,k]
    return x

def run(api,p,name):
    family,job=name[1:3],name[-2:]
    packed=family=='NB'
    positive=family=='PB'
    def grid(key):
        if name[0]=='C':return read(p[key])
        return api.matrix(p[key],max_rows=96,max_cols=128).astype(np.float32 if name[0]=='S' else float)
    a=grid('A')
    n=len(a)
    u=api.integer(p['upper'],0,n-1)
    l=u if positive else api.integer(p['lower'],0,n-1)
    if packed:
        if a.shape[1]!=1+l+u:raise ValueError('Use lower + upper + 1 columns.')
        full=np.zeros((n,n),a.dtype)
        for i,row in enumerate(a):
            for h,v in enumerate(row):
                j=i+h-l
                if 0<=j<n:full[i,j]=v
                elif v!=0:raise ValueError('Pad absent diagonal entries with zero.')
        a=full
    if a.shape!=(n,n) or np.any(np.triu(a,u+1)) or np.any(np.tril(a,-l-1)):
        raise ValueError('Use a square grid with zeros outside the band.')
    if p.get('trans',0) and api.integer(p['trans'],0,1):
        a=a.conj().T.copy()
        l,u=u,l
    if positive:
        if not np.array_equal(a,a.conj().T):raise ValueError('Expected Hermitian input.')
        try:r=np.linalg.cholesky(a).conj().T
        except np.linalg.LinAlgError as exc:raise ValueError('Expected positive definite input.') from exc
        piv=np.arange(n)
        bad=0
    else:r,piv,bad=factor(a,l,u,packed)
    meta={'Order':n}
    if bad:
        if job=='DI':return api.result({'Mantissa real':0,'Mantissa imaginary':0,'Exponent':0})
        if job=='CO':return api.result({'Reciprocal condition':0,'Zero pivot':bad})
        raise ValueError('Singular matrix at pivot '+str(bad))
    if job=='DI':
        m=complex((-1)**int(np.sum(piv!=np.arange(n))))
        e=0
        for v in r.diagonal():
            m*=complex(v) if not positive else float(abs(v))**2
            if not np.isfinite(m) or m==0:raise ValueError('Rescale matrix before computing determinant.')
            while abs(m)>=10:m/=10;e+=1
            while abs(m)<1:m*=10;e-=1
        return api.result({'Mantissa real':m.real,'Mantissa imaginary':m.imag,'Exponent':e})
    if job in ('CO','FS'):
        inverse=solve(r,piv,l,u,np.eye(n))
        norm=lambda z:float(magnitudes(z).astype(float).sum(axis=0).max())
        meta['Reciprocal condition']=1/norm(a)/norm(inverse)
        if job=='CO':return api.result(meta)
    if job=='FA':out=r
    else:
        b=grid('rhs')
        if b.shape!=(n,1):raise ValueError('Enter one right-hand side value per row.')
        out=np.linalg.solve(r,np.linalg.solve(r.conj().T,b)) if positive else solve(r,piv,l,u,b)
        wide=complex if np.iscomplexobj(a) else float
        A,B=a.astype(wide),b.astype(wide)
        x=out.astype(wide)
        residual=B-A@x
        if job=='IR':
            meta['Initial residual']=np.max(abs(residual))
            count=0
            for _ in range(6):
                dx=solve(r,piv,l,u,residual).astype(wide)
                trial=B-A@(x+dx)
                if np.max(abs(trial))>=np.max(abs(residual)):break
                x+=dx
                residual=trial
                count+=1
            meta['Accepted corrections']=count
            out=x
        meta['Residual infinity norm']=np.max(abs(residual))
    if np.iscomplexobj(out):
        labels=[s+str(i+1) for i in range(out.shape[1]) for s in ('Re ','Im ')]
        out=np.stack([out.real,out.imag],axis=-1).reshape(n,-1)
    else:labels=['Factor '+str(i+1) for i in range(n)] if job=='FA' else ['Solution']
    if job=='FA' and not positive:
        labels.append('Pivot')
        out=np.column_stack([out,piv+1])
    return api.result(meta,labels,out.tolist())

def register(api):
    for name in NAMES:
        family,job=name[1:3],name[-2:]
        compact=family=='NB'
        a=[[0,4,1],[1,4,1],[1,4,0]] if compact else [[4,1,0],[1,4,1],[0,1,4]]
        field=api.T('A','Diagonal rows' if compact else 'Full matrix',a,['1','2','3'])
        field['complex']=name.startswith('C')
        fields=[field,api.F('upper','Superdiagonals',1)]
        if family!='PB':fields.append(api.F('lower','Subdiagonals',1))
        if job in ('SL','FS','IR'):
            rhs=api.T('rhs','Right-hand side',[[5],[6],[5]],['b'])
            rhs['complex']=field['complex']
            fields.append(rhs)
        if job=='SL' and family!='PB':fields.append(api.F('trans','0 original, 1 transpose / adjoint',0))
        def handle(p,k=name):
            with np.errstate(over='raise',divide='raise',invalid='raise'):return run(api,p,k)
        api.register(name.lower(),'D - Band systems',name+' - '+LABEL[job],'SLATEC adaptation',
                     'Place the diagonal in column lower + 1. Pad missing entries with zeros.' if compact else 'Enter all entries including zeros outside the band.',fields,handle)
