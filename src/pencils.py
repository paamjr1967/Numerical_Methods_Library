'''Reduced EISPACK interfaces. See netlib.org/eispack/qzhes.f and rgg.f.'''
import math
import numpy as np

NAMES='QZIT QZVAL QZVEC QZHES RGG HQR HQR2 COMQR COMQR2 INVIT CINVIT'.split()

def reduce_pair(a,b):
    # Q.T A Z = H and Q.T B Z = T. Chase each subdiagonal bulge.
    n=len(a)
    q,t=np.linalg.qr(b)
    h=q.T@a
    z=np.eye(n)
    for j in range(n-2):
        for i in range(n-1,j+1,-1):
            ix=slice(i-1,i+1)
            x,y=h[ix,j]
            r=np.hypot(x,y)
            if r==0:continue
            g=np.array([[x,y],[-y,x]])/r
            h[ix]=g@h[ix]
            h[i,j]=0
            t[ix]=g@t[ix]
            q[:,ix]=q[:,ix]@g.T
            x,y=t[i,ix]
            r=np.hypot(x,y)
            if r==0:continue
            g=np.array([[y,x],[-x,y]])/r
            h[:,ix]=h[:,ix]@g
            t[:,ix]=t[:,ix]@g
            t[i,i-1]=0
            z[:,ix]=z[:,ix]@g
    return h,t,q,z

def schur_pair(a,b):
    # Explicit single-shift QZ. Active leading blocks are transformed by
    # unitary QR on the left and reversed QR (RQ) on the right.
    n=len(a)
    sa=np.max(abs(a)) or 1.
    sb=np.max(abs(b)) or 1.
    h,t,q,z=[v.astype(complex) for v in reduce_pair(a/sa,b/sb)]
    def left(u):
        k=len(u)
        h[:k]=u.conj().T@h[:k]
        t[:k]=u.conj().T@t[:k]
        q[:,:k]=q[:,:k]@u
    def right(v):
        k=len(v)
        h[:,:k]=h[:,:k]@v
        t[:,:k]=t[:,:k]@v
        z[:,:k]=z[:,:k]@v
    def restore(k):
        v,_=np.linalg.qr(t[:k,:k].conj().T[:,::-1])
        right(v[:,::-1])
        t[:k,:k]=np.triu(t[:k,:k])
    eps=np.finfo(float).eps
    steps=0
    for k in range(n,1,-1):
        u,sigma,_=np.linalg.svd(t[:k,:k])
        if sigma[-1]<=eps*k*sigma[0] and (np.any(t[:k,:k].diagonal()==0) or np.max(abs(t[:k,:k].diagonal()))<sigma[0]*eps):
            # Place a left null direction of B last, then align the
            # corresponding row of A with the last coordinate.
            left(u)
            if np.linalg.norm(h[k-1,:k])<=eps*k:raise ValueError('Singular or unresolved matrix pair.')
            v,_=np.linalg.qr(h[k-1,:k].conj()[:,None],mode='complete')
            right(v[:,::-1])
            t[k-1,:k]=0
            h[k-1,:k-1]=0
            restore(k-1)
            continue
        for it in range(160):
            if np.linalg.norm(h[k-1,:k-1])<=32*eps*np.linalg.norm(h[:k,:k]):
                h[k-1,:k-1]=0
                break
            x=h[k-2:k,k-2:k]
            y=t[k-2:k,k-2:k]
            # Trailing generalized quadratic in homogeneous coordinates.
            aa=y[0,0]*y[1,1]
            bb=x[1,0]*y[0,1]-x[0,0]*y[1,1]-x[1,1]*y[0,0]
            cc=x[0,0]*x[1,1]-x[0,1]*x[1,0]
            root=np.sqrt(bb*bb-4*aa*cc+0j)
            num=max((-bb+root,-bb-root),key=abs)/2
            candidates=[(num,aa),(cc,num),(x[1,1],y[1,1])]
            valid=[(al,be) for al,be in candidates[:2] if be!=0]
            al,be=min(valid,key=lambda pair:abs(pair[0]*y[1,1]-pair[1]*x[1,1])/math.hypot(abs(pair[0]),abs(pair[1]))) if valid else candidates[-1]
            if it%20==19:al,be=x[1,1]+abs(x[1,0]),y[1,1]
            u,_=np.linalg.qr(be*h[:k,:k]-al*t[:k,:k])
            left(u)
            restore(k)
            steps+=1
        else:raise ValueError('QZ iteration limit. Check scaling and matrix regularity.')
    if np.any((abs(h.diagonal())+abs(t.diagonal()))<=eps):
        raise ValueError('Singular or unresolved matrix pair.')
    return h*sa,t*sb,q,z,steps

def generalized(a,b):
    h,t,q,z,_=schur_pair(a,b)
    rows=[]
    vectors=[]
    for j,(al,be) in enumerate(zip(h.diagonal(),t.diagonal())):
        scale=max(abs(al),abs(be))
        alpha=al/scale
        if be!=0:alpha*=be.conjugate()/abs(be)
        beta=abs(be)/scale
        # Recover a right null direction in the leading Schur subspace.
        m=beta*h[:j+1,:j+1]-alpha*t[:j+1,:j+1]
        _,sing,vh=np.linalg.svd(m)
        null=vh[sing<=max(sing[0]*1e-13,sing[-1])].conj().T
        coeff=null@null[-1].conj()
        if np.linalg.norm(coeff)<1e-12:coeff=vh[-1].conj()
        x=z[:,:j+1]@(coeff/np.linalg.norm(coeff))
        vectors.append(x)
        rows.append([alpha.real,alpha.imag,beta,np.linalg.norm(beta*(a@x)-alpha*(b@x))])
    return np.array(rows),np.column_stack(vectors)

def shifted_qr(a):
    # Complex single-shift QR with trailing two-by-two shifts and deflation.
    n=len(a)
    norm=np.linalg.norm(a,np.inf) or 1.
    h=a.astype(complex)/norm
    q=np.eye(n,dtype=complex)
    for end in range(n,1,-1):
        for it in range(120):
            if abs(h[end-1,end-2])<=8*np.finfo(float).eps:
                h[end-1,end-2]=0
                break
            block=h[:end,:end]
            pair=np.linalg.eigvals(block[-2:,-2:])
            shift=pair[np.argmin(abs(pair-block[-1,-1]))]
            if it%20==19:shift=block[-1,-1]+.75*abs(block[-1,-2])
            u,_=np.linalg.qr(block-shift*np.eye(end))
            h[:end]=u.conj().T@h[:end]
            h[:,:end]=h[:,:end]@u
            q[:,:end]=q[:,:end]@u
            h[np.tril_indices(n,-2)]=0
        else:raise ValueError('QR iteration limit. Try RG or CG.')
    w,v=np.linalg.eig(h)
    return w*norm,q@v

def inverse(a,w):
    n=len(a)
    scale=max(np.linalg.norm(a,np.inf),abs(w)) or 1.
    t=a/scale-w/scale*np.eye(n)
    rng=np.random.default_rng(27)
    v=rng.normal(size=n)+1j*rng.normal(size=n)
    for _ in range(12):
        v=np.linalg.solve(t+(1+1j)*1e-12*np.eye(n),v)
        v/=np.linalg.norm(v)
        if np.linalg.norm(t@v)<1e-10:return v
    raise ValueError('Eigenvalue insufficiently accurate. Use the full precision result.')

def table(api,info,v):
    if np.iscomplexobj(v):
        cols=[s+str(i+1) for i in range(v.shape[1]) for s in ('Re ','Im ')]
        v=np.stack([v.real,v.imag],axis=-1).reshape(len(v),-1)
    else:cols=['Column '+str(i+1) for i in range(v.shape[1])]
    return api.result(info,cols,v.tolist())

def run(api,k,p):
    def grid(key):
        if k.startswith('C'):
            a=np.array([[complex(str(x).replace('i','j')) for x in row] for row in p[key]])
            if a.ndim!=2 or not np.isfinite(a).all():raise ValueError('Enter finite complex cells.')
        else:a=api.matrix(p[key],max_rows=48,max_cols=48)
        if not 1<=len(a)<=48 or len(a)!=a.shape[1]:raise ValueError('Use a square matrix of order 1 to 48.')
        return a
    a=grid('A')
    if k in ('QZHES','RGG','QZIT','QZVAL','QZVEC'):
        b=grid('B')
        if b.shape!=a.shape:raise ValueError('Match the matrix orders.')
        if k=='QZHES':
            h,t,q,z=reduce_pair(a,b)
            info={'A residual':np.linalg.norm(q.T@a@z-h),'B residual':np.linalg.norm(q.T@b@z-t)}
            return table(api,info,(h,t,q,z)[api.integer(p['part'],0,3)])
        if k=='QZIT':
            h,t,q,z,count=schur_pair(a,b)
            info={'QZ sweeps':count,'A residual':np.linalg.norm(q.conj().T@a@z-h),'B residual':np.linalg.norm(q.conj().T@b@z-t)}
            return table(api,info,(h,t,q,z)[api.integer(p['part'],0,3)])
        rows,v=generalized(a,b)
        info={'Max homogeneous residual':max(rows[:,3]),'Small beta count':int(sum(rows[:,2]<1e-12))}
        if k=='QZVEC' or (k=='RGG' and api.integer(p['part'],0,1)):return table(api,info,v)
        return api.result(info,['Alpha real','Alpha imaginary','Beta','Residual'],rows.tolist())
    if np.any(np.tril(a,-2)):raise ValueError('Entries below the first subdiagonal must be zero.')
    if k.endswith('INVIT'):
        w=complex(api.real(p['re']),api.real(p['im']))
        v=inverse(a,w)
        return table(api,{'Residual':np.linalg.norm(a@v-w*v)},v[:,None])
    w,v=shifted_qr(a)
    err=np.linalg.norm(a@v-v*w,axis=0)
    info={'Largest residual':max(err)}
    if k.endswith('2') and api.integer(p['part'],0,1):return table(api,info,v)
    return api.result(info,['Real','Imaginary','Residual'],np.column_stack([w.real,w.imag,err]).tolist())

def register(api):
    for k in NAMES:
        pair=k=='RGG' or k.startswith('QZ')
        f=api.T('A','Matrix A' if pair else 'Upper Hessenberg matrix',[[2,1],[1,2]],['1','2'])
        f['complex']=k.startswith('C')
        fields=[f]
        title='Shifted QR eigenvalues'
        if pair:
            title='Generalized eigenpairs' if k=='RGG' else 'Hessenberg-triangular reduction'
            fields.append(api.T('B','Matrix B',[[1,0],[0,1]],['1','2']))
        if k.startswith('QZ') and k!='QZHES':title={'QZIT':'Complex Schur pair','QZVAL':'Homogeneous eigenvalues','QZVEC':'Right eigenvectors'}[k]
        if k in ('QZHES','QZIT'):fields.append(api.F('part','0 H, 1 T, 2 Q, 3 Z',0))
        if k=='RGG' or k.endswith('2'):fields.append(api.F('part','0 eigenvalues, 1 right vectors',0))
        if k.endswith('INVIT'):
            title='Inverse iteration'
            fields.extend([api.F('re','Eigenvalue real part',1),api.F('im','Imaginary part',0)])
        def handle(p,key=k):
            with np.errstate(over='raise',divide='raise',invalid='raise'):return run(api,key,p)
        api.register(k.lower(),'D - Hessenberg and generalized eigenproblems',k+' - '+title,'EISPACK adaptation',
                     'Use alpha / beta only for nonzero beta.' if k=='RGG' else 'Maximum matrix order 48.',fields,handle)
