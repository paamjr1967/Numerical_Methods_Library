'''EISPACK adaptations for balancing and selected tridiagonal spectra.'''
import numpy as np
from complex_matrix import read
from eigen24 import ql

NAMES='BALANC BALBAK CBAL CBABK2 BISECT TRIDIB TSTURM TINVIT IMTQLV'.split()

def balance(a):
    n=len(a)
    p=np.arange(n)
    d=np.ones(n)
    b=a.copy()
    lo,hi=0,n-1
    def swap(i,j):
        b[[i,j]]=b[[j,i]]
        b[:,[i,j]]=b[:,[j,i]]
        p[[i,j]]=p[[j,i]]
    while lo<hi:
        s=b[lo:hi+1,lo:hi+1].copy()
        np.fill_diagonal(s,0)
        rows=np.flatnonzero(~s.any(axis=1))
        cols=np.flatnonzero(~s.any(axis=0))
        if len(rows):swap(lo+rows[-1],hi);hi-=1
        elif len(cols):swap(lo+cols[0],lo);lo+=1
        else:break
    for _ in range(100):
        changed=False
        for i in range(lo,hi+1):
            js=[j for j in range(lo,hi+1) if j!=i]
            r=abs(b[i,js]).sum()
            c=abs(b[js,i]).sum()
            if not r or not c:continue
            f=2.**round(.5*(np.log2(r)-np.log2(c)))
            if c*f+r/f<.95*(r+c):
                b[i,:]/=f
                b[:,i]*=f
                d[i]*=f
                changed=True
        if not changed:return b,p,d,lo,hi
    raise ValueError('Balance iteration limit.')

def count(d,e,x):
    # Negative inertia of T-xI. A zero pivot with a nonzero neighbor
    # contributes one negative eigenvalue in a two-by-two block.
    i=total=0
    carry=0.
    while i<len(d):
        v=d[i]-x-carry
        carry=0.
        if v==0 and i<len(e) and e[i]!=0:
            total+=1
            i+=2
            continue
        if v<0:total+=1
        if i<len(e) and e[i]!=0:carry=e[i]**2/v
        i+=1
    return total

def roots(d,e,start,end,tol):
    radius=np.r_[0,abs(e)]+np.r_[abs(e),0]
    for j in range(start,end):
        l=min(d-radius)
        r=max(d+radius)
        for _ in range(340):
            mid=l+(r-l)/2
            if mid==l or mid==r or r-l<=tol:break
            if count(d,e,mid)<=j:l=mid
            else:r=mid
        else:raise ValueError("Bisection limit. Rescale the matrix or set an absolute tolerance.")
        yield (l+r)/2

def inverse(a,w):
    scale=np.linalg.norm(a,np.inf) or 1.
    t=a/scale
    rng=np.random.default_rng(26)
    out=np.empty((len(a),len(w)))
    for j,value in enumerate(w):
        v=rng.normal(size=len(a))
        old=out[:,:j]
        for _ in range(10):
            q=np.linalg.solve(t-(value/scale+1e-13)*np.eye(len(a)),v)
            for _ in range(2):q-=old@(old.T@q)
            norm=np.linalg.norm(q)
            if not norm:raise ValueError('Dependent inverse iterates.')
            v=q/norm
            if np.linalg.norm(t@v-value/scale*v)<1e-11:break
        if np.linalg.norm(t@v-value/scale*v)>1e-8:
            raise ValueError('Inverse iteration failed. Reduce tolerance.')
        out[:,j]=v
    return out

def run(api,k,p):
    if k in NAMES[:4]:
        def grid(key):
            if k.startswith('C'):return read(p[key]).astype(complex)
            return api.matrix(p[key],max_rows=96,max_cols=96)
        a=grid('A')
        if len(a)!=a.shape[1]:raise ValueError('Use a square matrix.')
        b,perm,d,l,h=balance(a)
        info={'First active':l+1,'Last active':h+1}
        if k in ('BALBAK','CBABK2'):
            v=grid('B')
            if len(v)!=len(a):raise ValueError('Match the number of rows.')
            b=(d[:,None]*v)[np.argsort(perm)]
        elif api.integer(p['part'],0,1):
            return api.result(info,['Original row','Scale'],np.column_stack([perm+1,d]).tolist())
        if np.iscomplexobj(b):
            labels=[s+str(i+1) for i in range(b.shape[1]) for s in ('Re ','Im ')]
            return api.result(info,labels,np.stack([b.real,b.imag],axis=-1).reshape(len(a),-1).tolist())
        return api.result(info,['Column '+str(i+1) for i in range(b.shape[1])],b.tolist())
    data=api.matrix(p['tri'],max_rows=64)
    if data.shape[1]!=2 or data[0,0]!=0:raise ValueError('Use lower and diagonal columns starting with zero in lower.')
    d,e=data[:,1],data[1:,0]
    n=len(d)
    if np.max(abs(data))>1e100:raise ValueError('Rescale entries to at most 1e100.')
    if k=='IMTQLV':
        cuts=[0,*list(np.flatnonzero(e==0)+1),n]
        pairs=[]
        for j,(l,r) in enumerate(zip(cuts,cuts[1:])):
            vals,_=ql(d[l:r],e[l:r-1])
            pairs.extend([v,j+1] for v in vals)
        return api.result({'Blocks':len(cuts)-1},['Eigenvalue','Block'],sorted(pairs))
    if k in ('TRIDIB','TINVIT'):
        start=api.integer(p['first'],1,n)-1
        end=api.integer(p['last'],start+1,n)
    else:
        a,b=api.real(p['a']),api.real(p['b'])
        if a>=b:raise ValueError('Use increasing bounds.')
        start,end=count(d,e,a),count(d,e,b)
    tol=api.real(p['tol'])
    if tol<0:raise ValueError('Tolerance must be nonnegative.')
    w=list(roots(d,e,start,end,tol))
    info={'Selected':len(w)}
    if not w or k in ('BISECT','TRIDIB'):
        return api.result(info,['Index','Eigenvalue'],[[start+i+1,v] for i,v in enumerate(w)])
    t=np.diag(d)+np.diag(e,1)+np.diag(e,-1)
    v=inverse(t,w)
    err=np.linalg.norm(t@v-v*w,axis=0)
    return api.result(info,['Eigenvalue','Residual']+['v'+str(i+1) for i in range(n)],np.column_stack([w,err,v.T]).tolist())

def register(api):
    for k in NAMES:
        if k in NAMES[:4]:
            fields=[api.T('A','Original matrix',[[1,1024],[1,2]],['1','2'])]
            title='Balance matrix'
            if k in ('BALBAK','CBABK2'):
                title='Restore right eigenvectors'
                fields.append(api.T('B','Balanced vector columns',[[1],[1]],['1']))
            else:fields.append(api.F('part','0 matrix, 1 permutation and scales',0))
            for f in fields:
                if f['kind']=='table':f['complex']=k.startswith('C')
            tip='Supply the original matrix in both steps.'
        else:
            fields=[api.T('tri','Tridiagonal entries',[[0,2],[1,2],[1,2]],['Lower','Diagonal'])]
            title='Selected eigenpairs' if k in ('TSTURM','TINVIT') else 'Selected eigenvalues'
            tip='Use zero in the first lower cell.'
            if k in ('TRIDIB','TINVIT'):fields.extend([api.F('first','First index',1),api.F('last','Last index',2)])
            elif k=='IMTQLV':title='Eigenvalues by block'
            else:fields.extend([api.F('a','Inclusive lower bound',0),api.F('b','Exclusive upper bound',3)])
            if k!='IMTQLV':fields.append(api.F('tol','Absolute tolerance (0 automatic)',0))
        def handle(p,key=k):
            with np.errstate(over='raise',invalid='raise',divide='raise'):return run(api,key,p)
        api.register(k.lower(),'D - Balanced and selected spectra',k+' - '+title,'EISPACK adaptation',tip,fields,handle)
