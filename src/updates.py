'''Reduced LINPACK factor interfaces for interactive calculations.'''
import numpy as np
from complex_matrix import read

OPS={'CHDC':'Pivoted Cholesky','CHUD':'Add observation','CHDD':'Remove observation','CHEX':'Cyclic column shift'}
NAMES=[t+k for t in 'SDC' for k in OPS]+['CQRDC','CQRSL','CSVDC']
OPS.update(QRDC='Complex QR',QRSL='Complex least squares',SVDC='Complex singular values')

def adj(a):return a.conj().T

def pivoted(a,permute):
    if not np.array_equal(a,adj(a)):raise ValueError('Use symmetric or Hermitian input.')
    n=len(a)
    p=np.arange(n)
    r=np.zeros_like(a)
    w=a.copy()
    tol=np.max(abs(a))*n*np.finfo(float).eps
    for k in range(n):
        j=k+int(np.argmax(w.diagonal()[k:].real)) if permute else k
        if j!=k:
            p[[k,j]]=p[[j,k]]
            w[[k,j]]=w[[j,k]]
            w[:,[k,j]]=w[:,[j,k]]
            r[:,[k,j]]=r[:,[j,k]]
        if w[k,k].real<=tol:
            if np.max(abs(w[k:,k:]))>tol:raise ValueError('Positive pivot unavailable. Enable pivoting or check definiteness.')
            return r,p,k
        r[k,k]=np.sqrt(w[k,k].real)
        z=r[k,k+1:]=w[k,k+1:]/r[k,k]
        w[k+1:,k+1:]-=np.outer(z.conj(),z)
    return r,p,n

def modify(r,x,sign):
    # Apply rotations to [R; x], hyperbolic for a removal.
    r=r.copy()
    x=x.copy()
    for i in range(len(x)):
        d=r[i,i].real
        s=x[i]/d
        if sign<0 and abs(s)>=1:raise ValueError('Removal would destroy positive definiteness.')
        c=np.hypot(1.,abs(s)) if sign>0 else np.sqrt((1-abs(s))*(1+abs(s)))
        r[i,i]=c*d
        tail=x[i+1:].copy()
        old=r[i,i+1:].copy()
        r[i,i+1:]=(old+sign*s.conjugate()*tail)/c
        x[i+1:]=(tail-s*old)/c
    return r

def output(api,info,z,T):
    z=z.astype(T)
    if np.iscomplexobj(z):
        labels=[s+str(i+1) for i in range(z.shape[1]) for s in ('Re ','Im ')]
        z=np.stack([z.real,z.imag],axis=-1).reshape(len(z),-1)
    else:labels=['Column '+str(j+1) for j in range(z.shape[1])]
    return api.result(info,labels,z.tolist())

def run(api,p,name):
    op=name[1:]
    T={'C':np.complex64,'D':np.float64,'S':np.float32}[name[0]]
    def grid(k):
        if name[0]=='C':return read(p[k]).astype(complex)
        return api.matrix(p[k],max_rows=96,max_cols=96).astype(T).astype(float)
    a=grid('A')
    m,n=a.shape
    info={}
    if op=='SVDC':
        u,s,vh=np.linalg.svd(a,full_matrices=False)
        mode=api.integer(p['part'],0,2)
        info['Rank at single precision']=int(sum(s>max(m,n)*s[0]*np.finfo(np.float32).eps))
        if mode==0:return api.result(info,['Singular value'],s.astype(np.float32)[:,None].tolist())
        return output(api,info,u if mode==1 else adj(vh),T)
    if op in ('QRDC','QRSL'):
        q,r=np.linalg.qr(a,mode='reduced')
        if op=='QRDC':
            info['Reconstruction error']=np.max(abs(q@r-a))
            return output(api,info,(q,r)[api.integer(p['part'],0,1)],T)
        b=grid('v')
        if b.shape!=(m,1) or m<n:raise ValueError('Require rows >= columns and one response per row.')
        if np.linalg.matrix_rank(r,tol=np.linalg.norm(r)*max(m,n)*np.finfo(np.float32).eps)<n:
            raise ValueError('Need independent columns. Inspect CSVDC.')
        x=np.linalg.solve(r,adj(q)@b)
        fit=a@x
        info['Residual norm']=np.linalg.norm(b-fit)
        return output(api,info,(x,fit,b-fit)[api.integer(p['part'],0,2)],T)
    if m!=n:raise ValueError('Enter a square grid.')
    if op=='CHDC':
        r,perm,rank=pivoted(a,api.integer(p['pivot'],0,1))
        info['Numerical rank']=rank
        target=a[perm][:,perm]
    else:
        if np.any(np.tril(a,-1)) or np.any(a.diagonal().imag!=0) or np.any(a.diagonal().real<=0):
            raise ValueError('Supply upper R with real positive diagonal.')
        target=adj(a)@a
        if op=='CHEX':
            k=api.integer(p['first'],1,n)-1
            end=api.integer(p['last'],k+1,n)
            direction=api.integer(p['job'],1,2)
            perm=np.arange(n)
            perm[k:end]=np.roll(perm[k:end],1 if direction==1 else -1)
            target=target[perm][:,perm]
            r=np.linalg.qr(a[:,perm],mode='r')
            r=(r.diagonal().conj()/abs(r.diagonal()))[:,None]*r
            np.fill_diagonal(r,abs(r.diagonal()))
        else:
            v=grid('v')
            if v.shape!=(n,1):raise ValueError('Enter one observation component per row.')
            sign=1 if op=='CHUD' else -1
            r=modify(a,v[:,0],sign)
            target+=sign*np.outer(v[:,0].conj(),v[:,0])
            perm=None
    if perm is not None:info['Column order']=', '.join(map(str,perm+1))
    rounded=r.astype(T).astype(a.dtype)
    info['Maximum reconstruction error']=np.max(abs(adj(rounded)@rounded-target))
    return output(api,info,r,T)

def register(api):
    for name in NAMES:
        op=name[1:]
        chol=op in ('CHUD','CHDD','CHEX')
        fields=[api.T('A','Upper factor R' if chol else 'Matrix A',[[3,1],[0,2]] if chol else [[3,1],[1,4]],['1','2'])]
        if op=='CHDC':fields.append(api.F('pivot','Diagonal pivoting (0 off, 1 on)',1))
        if op in ('CHUD','CHDD','QRSL'):
            fields.append(api.T('v','Response' if op=='QRSL' else 'Observation x',[[1],[1]],['Value']))
        if op=='CHEX':fields.extend([api.F('first','First column',1),api.F('last','Last column',2),api.F('job','1 right, 2 left',1)])
        if op in ('QRDC','QRSL','SVDC'):
            fields.append(api.F('part',{'QRDC':'0 Q, 1 R','QRSL':'0 solution, 1 fitted, 2 residual','SVDC':'0 values, 1 U, 2 V'}[op],0))
        for f in fields:
            if f['kind']=='table':f['complex']=name.startswith('C')
        def handle(p,key=name):
            with np.errstate(over='raise',invalid='raise',divide='raise'):return run(api,p,key)
        api.register(name.lower(),'D - Factor updates and complex decompositions',name+' - '+OPS[op],
                     'LINPACK adaptation','Use a real positive diagonal in R.' if chol else 'Enter one number per cell.',fields,handle)
