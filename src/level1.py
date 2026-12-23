"""Adaptations of SLATEC 4.1 vector loops, https://netlib.org/slatec/lin/.
Lawson, Hanson, Kincaid and Krogh. See README for storage and return conventions.
"""
import numpy as np

GROUPS = {
    'dot': 'DDOT SDOT DSDOT CDOTC CDOTU',
    'scale': 'DSCAL SSCAL CSSCAL',
    'copy': 'DCOPY CCOPY',
    'rotate': 'DROT SROT CSROT',
    'givens': 'DROTG SROTG',
    'axpy': 'SAXPY CAXPY',
    'swap': 'SSWAP CSWAP',
    'asum': 'SASUM SCASUM',
    'imax': 'ISAMAX ICAMAX',
}
OPS = {name: op for op, names in GROUPS.items() for name in names.split()}
COMPLEX = set('CAXPY CCOPY CDOTC CDOTU CSROT CSWAP CSSCAL SCASUM ICAMAX'.split())

def givens(a,b,T):
    """Return r,z,c,s following the SLATEC convention for equal magnitudes."""
    a,b=T(a),T(b)
    if abs(a)>abs(b):
        u=a+a
        v=b/u
        r=np.sqrt(T(.25)+v*v)*u
        c=a/r
        s=v*(c+c)
        return r,s,c,s
    if b==0:
        return a,b,T(1),T(0)
    u=b+b
    v=a/u
    r=np.sqrt(T(.25)+v*v)*u
    s=b/r
    c=v*(s+s)
    return r,T(1)/c if c else T(1),c,s

def run(name,n=0,x=(),incx=1,y=(),incy=1,*,a=1,b=0,c=1,s=0):
    """Run a named kernel with signed storage increments. Inputs are copied.
    For rotations supply c,s. For ROTG supply only a,b. See README for outputs.
    """
    from nml import stride_indices
    op=OPS[name]
    T=np.complex64 if name in COMPLEX else (np.float64 if name.startswith('D') and name!='DSDOT' else np.float32)
    R=np.float64 if T==np.float64 else np.float32
    with np.errstate(over='raise',divide='raise',invalid='raise'):
        if op=='givens':
            return givens(a,b,R)
        X=np.array(x,dtype=T,copy=True)
        Y=np.array(y,dtype=T,copy=True)
        if X.ndim!=1 or Y.ndim!=1 or not np.isfinite(X).all() or not np.isfinite(Y).all():
            raise ValueError('Expected finite one-dimensional vectors.')
        ix=stride_indices(n,incx,len(X))
        if op=='scale':
            for i in ix:
                X[i]*=R(a)
            return X
        if op in ('asum','imax'):
            total=R(0)
            best=0
            peak=R(-1)
            for k,i in enumerate(ix,1):
                u,v=abs(X[i].real),abs(X[i].imag)
                if op=='asum':
                    total=total+u+v
                elif u+v>peak:
                    peak,best=u+v,k
            return total if op=='asum' else best
        iy=stride_indices(n,incy,len(Y))
        total=np.float64(0) if name=='DSDOT' else T(0)
        for i,j in zip(ix,iy):
            u,v=X[i],Y[j]
            if op=='copy':
                Y[j]=u
            elif op=='swap':
                X[i],Y[j]=v,u
            elif op=='axpy':
                Y[j]=v+T(a)*u
            elif op=='rotate':
                X[i],Y[j]=R(c)*u+R(s)*v,R(c)*v-R(s)*u
            elif name=='DSDOT':
                total+=np.float64(u)*np.float64(v)
            elif op=='dot':
                total+=(u.conjugate() if name=='CDOTC' else u)*v
        if op=='dot':
            return total
        return (X,Y) if op in ('swap','rotate') else Y

def register_all(api):
    """Construct the mobile input forms for the additional vector routines."""
    for name,op in OPS.items():
        cm=name in COMPLEX
        paired=op in ('copy','swap','rotate','dot','axpy')
        fields=[]
        if op!='givens':
            labels=['Re x','Im x'] if cm else ['x']
            if paired:
                labels+=['Re y','Im y'] if cm else ['y']
            rows=[[1,2,3,4],[2,1,4,3]] if cm else [[1,3],[2,4]]
            fields.append(api.T('data','Vector components',[r[:len(labels)] for r in rows],labels))
        if op in ('scale','axpy','givens'):
            fields.append(api.F('a','a (real part)' if name=='CAXPY' else 'a',3))
        if name=='CAXPY':
            fields.append(api.F('ai','a (imaginary part)',1))
        if op=='givens':
            fields.append(api.F('b','b',4))
        if op=='rotate':
            fields.extend([api.F('c','Cosine c',.6),api.F('s','Sine s',.8)])
        desc={'dot':'Conjugate x before dot product' if name=='CDOTC' else 'Dot product without conjugation',
              'asum':'Sum of absolute component parts','imax':'First maximum by sum of absolute parts, one-based',
              'copy':'Copy x into y','axpy':'Compute a*x + y','rotate':'Return c*x+s*y and c*y−s*x',
              'scale':'Multiply x by a','swap':'Exchange x and y','givens':'Generate rotation r, z, c, s'}[op]
        def handle(p,name=name,op=op,cm=cm,paired=paired):
            kw={k:api.real(v) for k,v in p.items() if k!='data'}
            if 'ai' in kw:
                kw['a']=complex(kw['a'],kw.pop('ai'))
            if op=='givens':
                return api.result(dict(zip(['r','z','c','s'],run(name,**kw))))
            data=api.matrix(p['data'],max_cols=4)
            stride=2 if cm else 1
            if data.shape[1]!=stride*(2 if paired else 1):
                raise ValueError('Incorrect number of vector columns.')
            def column(j):
                return data[:,j]+1j*data[:,j+1] if cm else data[:,j]
            v=run(name,len(data),column(0),y=column(stride) if paired else (),**kw)
            if np.isscalar(v):
                return api.result({'Real':v.real,'Imaginary':v.imag} if np.iscomplexobj(v) else {'Value':v})
            vectors=v if isinstance(v,tuple) else (v,)
            out={}
            for label,w in zip(['x','y'] if len(vectors)==2 else ['y' if op in ('copy','axpy') else 'x'],vectors):
                if cm:
                    out['Re '+label],out['Im '+label]=w.real,w.imag
                else:
                    out[label]=w
            return api.result({},list(out),np.column_stack(list(out.values())).tolist())
        api.register(name.lower(),'D · BLAS vector routines',name+' · '+desc,'SLATEC 4.1 · Python adaptation',desc+'. Unit strides in the form. Signed strides in the API.',fields,handle)

def inventory():
    from pathlib import Path
    entries=[]
    for row in Path(__file__).with_name('index.tsv').read_text().splitlines():
        name,role,gams,records,comments,deps=row.split('\t')
        from import_catalog import PORTS
        adapted=name in PORTS
        entries.append(dict(name=name,gams=gams,purpose=role+' · direct dependencies: '+(deps or 'none'),
                            status='Adapted in Python' if adapted else 'Pending migration'))
    return dict(entries=entries,message=f'{len(entries)} Netlib entries · 902 user-callable · 539 auxiliary. Pending entries are for reference only.')

