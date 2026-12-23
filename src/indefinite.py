'''Symmetric indefinite drivers adapted from Netlib LINPACK SI/SP/HI/HP.
Explicit U, D and permutation instead of the original in-place workspace.
'''
import math
import numpy as np
from complex_matrix import read
from conditioning import magnitudes

JOBS={'FA':'Block factorization','SL':'Solve','CO':'Condition','DI':'Determinant and inverse'}
NAMES=[prefix+storage+job for prefix in ('SS','DS','CS','CH') for storage in 'IP' for job in JOBS]

def adj(a,h):
    return a.conj().T if h else a.T

def factor(a,h):
    # Upper Bunch-Kaufman elimination. A[p,p] = U D U* (or U D U^T).
    n=len(a)
    p=np.arange(n)
    u=np.eye(n,dtype=a.dtype)
    d=np.zeros_like(a)
    blocks=np.ones(n,int)
    alpha=(1+math.sqrt(17))/8
    w=a.copy()
    k=n-1
    while k>=0:
        size=1
        j=k
        if k:
            col=magnitudes(w[:k,k])
            i=int(np.argmax(col))
            peak=col[i]
            if magnitudes(w[k,k])<alpha*peak:
                row=magnitudes(w[i,:k+1])
                row[i]=0
                r=row.max()
                if magnitudes(w[i,i])>=alpha*r:j=i
                elif magnitudes(w[k,k])<alpha*peak*(peak/r):size,j=2,i
        b=k+1-size
        if j!=b:
            w[[b,j],:]=w[[j,b],:]
            w[:,[b,j]]=w[:,[j,b]]
            u[[b,j],k+1:]=u[[j,b],k+1:]
            p[[b,j]]=p[[j,b]]
        sl=slice(b,k+1)
        D=w[sl,sl].copy()
        d[sl,sl]=D
        if size==2:blocks[sl]=[2,0]
        if b and (size==2 or D[0,0]!=0):
            v=w[:b,sl]
            mult=np.linalg.solve(D.T,v.T).T
            u[:b,sl]=mult
            rem=w[:b,:b]-mult@adj(v,h)
            w[:b,:b]=np.triu(rem)+adj(np.triu(rem,1),h)
            if h:np.fill_diagonal(w[:b,:b],rem.diagonal().real)
        k=b-1
    return u,d,p,blocks

def solve(parts,rhs,h):
    u,d,p,blocks=parts
    y=rhs[p].copy()
    for i in reversed(range(len(p))):y[i]-=u[i,i+1:]@y[i+1:]
    for i,s in enumerate(blocks):
        if s:
            ix=slice(i,i+s)
            y[ix]=np.linalg.solve(d[ix,ix],y[ix])
    v=adj(u,h)
    for i in range(len(p)):y[i]-=v[i,:i]@y[:i]
    return y[np.argsort(p)]

def driver(api,name,params):
    h=name[1]=='H'
    packed=name[2]=='P'
    job=name[-2:]
    def grid(k):
        if name[0]=='C':return read(params[k]).astype(complex)
        a=api.matrix(params[k],max_rows=96,max_cols=96)
        return a.astype(np.float32).astype(float) if name[0]=='S' else a
    a=grid('A')
    if packed:
        v=a.ravel()
        n=(math.isqrt(8*len(v)+1)-1)//2
        if min(a.shape)!=1 or n*(n+1)//2!=len(v):raise ValueError('Enter one triangular-length vector.')
        a=np.zeros((n,n),dtype=v.dtype)
        for j in range(n):
            start=j*(j+1)//2
            a[:j+1,j]=v[start:start+j+1]
            a[j,:j]=a[:j,j].conj() if h else a[:j,j]
    n=len(a)
    if a.shape!=(n,n) or not np.array_equal(a,adj(a,h)):
        raise ValueError('Use a Hermitian matrix.' if h else 'Use a symmetric matrix.')
    parts=factor(a,h)
    u,d,p,blocks=parts
    info={'Order':n,'Two by two blocks':int(sum(blocks==2))}
    if job=='FA':
        out=np.triu(u,1)+d
        info['Reconstruction error']=np.max(abs(a[p][:,p]-u@d@adj(u,h)))
    else:
        if job=='SL':
            rhs=grid('rhs')
            if rhs.shape!=(n,1):raise ValueError('Enter one RHS value per row.')
        else:rhs=np.eye(n,dtype=a.dtype)
        if job=='DI':
            sign,log=np.linalg.slogdet(d)
            exponent=math.floor(log/math.log(10)) if sign else 0
            m=sign*math.exp(log-exponent*math.log(10)) if sign else 0.
            if abs(m)>=10:m/=10;exponent+=1
            if 0<abs(m)<1:m*=10;exponent-=1
            info.update({'Mantissa real':m.real,'Mantissa imaginary':m.imag,'Exponent':exponent})
            if h or not np.iscomplexobj(a):
                eig=np.linalg.eigvalsh(d)
                info.update({'Positive':int(sum(eig>0)),'Negative':int(sum(eig<0)),'Zero':int(sum(eig==0))})
        try:out=solve(parts,rhs,h)
        except np.linalg.LinAlgError:
            if job=='SL':raise ValueError('Singular system.')
            info['Status']='Singular'
            if job=='CO':info['Reciprocal condition']=0.
            return api.result(info)
        if job=='CO':
            norm=lambda z:magnitudes(z).sum(axis=0).max()
            j=int(np.argmax(magnitudes(out).sum(axis=0)))
            info['Reciprocal condition']=1./norm(out)/norm(a)
            out=out[:,j:j+1]/norm(out)
        else:info['Maximum residual']=np.max(abs(a@out-rhs))
    if np.iscomplexobj(out):
        labels=[s+str(i+1) for i in range(out.shape[1]) for s in ('Re ','Im ')]
        out=np.stack([out.real,out.imag],axis=-1).reshape(n,-1)
    else:labels=[{'FA':'Factor','SL':'Solution','DI':'Inverse','CO':'Direction'}[job]+' '+str(i+1) for i in range(out.shape[1])]
    if job=='FA':
        labels+=['Source row','Block']
        out=np.column_stack([out,p+1,blocks])
    return api.result(info,labels,out.tolist())

def register(api):
    for name in NAMES:
        packed=name[2]=='P'
        job=name[-2:]
        a=[[0],[2],[1]] if packed else [[0,2],[2,1]]
        f=api.T('A','Upper triangle by columns' if packed else 'Full matrix',a,['1','2'][:len(a[0])])
        fields=[f]
        if job=='SL':fields.append(api.T('rhs','Right-hand side',[[2],[3]],['b']))
        for item in fields:item['complex']=name.startswith('C')
        def handle(p,key=name):
            with np.errstate(over='raise',divide='raise',invalid='raise'):return driver(api,key,p)
        api.register(name.lower(),'D - Indefinite systems',name+' - '+JOBS[job],
                     'LINPACK adaptation',('Hermitian' if name[1]=='H' else 'Symmetric')+' input. Indefinite matrices allowed.',fields,handle)
