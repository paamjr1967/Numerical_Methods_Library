"""Numerical_Methods_Library: guided forms, short numerical kernels and menu registry."""
from __future__ import annotations
import ast
import html
import math
import operator
import sys
from collections import OrderedDict
import numpy as np

VERSION = '1.0.0'
MAX_ROWS = 4096
FUN = {k: getattr(math,k) for k in ('sin','cos','tan','asin','acos','atan','sinh','cosh','tanh','exp','log','log10','sqrt','gamma','lgamma','erf','erfc','floor','ceil')}
FUN['abs'] = abs
CON = {'pi':math.pi,'e':math.e}
OPS = {ast.Add:operator.add,ast.Sub:operator.sub,ast.Mult:operator.mul,ast.Div:operator.truediv,ast.Pow:operator.pow,ast.Mod:operator.mod}

def real(value):
    """Convert a numeric value to a finite Python float; reject NaN/Inf."""
    v=float(value)
    if not math.isfinite(v): raise ValueError('Only finite real numbers are accepted.')
    return v

def integer(v, lower=1, upper=4096):
    x=real(v)
    if not x.is_integer() or not lower <= x <= upper: raise ValueError(f'Expected integer in [{lower}, {upper}].')
    return int(x)

def parse_expression(source, variables=()):
    """Parse real mathematics; returns a callable and the validated AST. No eval/exec."""
    if not isinstance(source,str) or len(source)>512: raise ValueError('Expression too long (512 characters maximum).')
    expr=ast.parse(source.strip().replace('^','**').replace('π','pi').replace('−','-').replace('×','*').replace('÷','/'),mode='eval')
    if sum(1 for _ in ast.walk(expr))>160: raise ValueError('Expression too complex.')
    def check(n):
        if isinstance(n,ast.Constant) and type(n.value) in (int,float): real(n.value); return
        if isinstance(n,ast.Name) and n.id in (*variables,*CON): return
        if isinstance(n,ast.UnaryOp) and type(n.op) in (ast.USub,ast.UAdd): check(n.operand); return
        if isinstance(n,ast.BinOp) and type(n.op) in OPS: check(n.left); check(n.right); return
        if isinstance(n,ast.Call) and isinstance(n.func,ast.Name) and n.func.id in FUN and len(n.args)==1 and not n.keywords: check(n.args[0]); return
        raise ValueError('Unsupported expression. Use real numbers, approved functions and named variables only.')
    check(expr.body)
    def walk(n,env):
        if isinstance(n,ast.Constant): return real(n.value)
        if isinstance(n,ast.Name): return env[n.id] if n.id in env else CON[n.id]
        if isinstance(n,ast.UnaryOp): return real((-1 if isinstance(n.op,ast.USub) else 1)*walk(n.operand,env))
        if isinstance(n,ast.BinOp):
            a,b=walk(n.left,env),walk(n.right,env)
            if isinstance(n.op,ast.Pow) and abs(b)>1000: raise ValueError('Exponent magnitude exceeds 1000.')
            return real(OPS[type(n.op)](a,b))
        return real(FUN[n.func.id](walk(n.args[0],env)))
    def f(*args):
        if len(args)!=len(variables): raise ValueError('Wrong number of arguments.')
        try: return walk(expr.body,dict(zip(variables,map(real,args))))
        except (ArithmeticError,TypeError) as exc: raise ValueError('Expression is undefined or outside the supported real range.') from exc
    return f,expr.body

def mathml(source,variables=('x','y','t')+tuple('x'+str(i+1) for i in range(12))):
    """Render the allowed equation syntax as MathML (fractions, powers, roots, functions)."""
    _,node=parse_expression(source,variables)
    def w(n):
        if isinstance(n,ast.Constant): return f'<mn>{html.escape(str(n.value))}</mn>'
        if isinstance(n,ast.Name): return f'<mi>{html.escape("π" if n.id=="pi" else n.id)}</mi>'
        if isinstance(n,ast.UnaryOp): return '<mrow><mo>'+('−' if isinstance(n.op,ast.USub) else '+')+'</mo>'+w(n.operand)+'</mrow>'
        if isinstance(n,ast.Call):
            a=w(n.args[0]); fn=n.func.id
            if fn=='sqrt': return '<msqrt>'+a+'</msqrt>'
            if fn=='abs': return '<mrow><mo>|</mo>'+a+'<mo>|</mo></mrow>'
            return f'<mrow><mi>{fn}</mi><mo>(</mo>{a}<mo>)</mo></mrow>'
        a,b=w(n.left),w(n.right)
        if isinstance(n.op,ast.Div): return '<mfrac>'+a+b+'</mfrac>'
        if isinstance(n.op,ast.Pow): return '<msup><mrow><mo>(</mo>'+a+'<mo>)</mo></mrow>'+b+'</msup>'
        return '<mrow><mo>(</mo>'+a+'<mo>'+{ast.Add:'+',ast.Sub:'−',ast.Mult:'×',ast.Mod:' mod '}[type(n.op)]+'</mo>'+b+'<mo>)</mo></mrow>'
    return '<math xmlns="http://www.w3.org/1998/Math/MathML" display="block">'+w(node)+'</math>'

def matrix(data, max_rows=MAX_ROWS, max_cols=128):
    """Validate a rectangular nonempty finite real matrix."""
    a=np.asarray(data,dtype=float)
    if a.ndim!=2 or not 0<a.shape[0]<=max_rows or not 0<a.shape[1]<=max_cols or not np.isfinite(a).all(): raise ValueError('Enter a nonempty rectangular table of finite numbers within size limits.')
    return a

def vector(data):
    return matrix(data).ravel().tolist()

def stride_indices(n,inc,size):
    """Translate Fortran BLAS one-based strided traversal to zero-based indices."""
    if not isinstance(n,int) or not isinstance(inc,int): raise ValueError('n and increment must be integers.')
    if n<=0: return []
    start=(1-n)*inc if inc<0 else 0
    idx=range(start,start+n*inc,inc) if inc else [0]*n
    indices=list(idx)
    if min(indices)<0 or max(indices)>=size: raise ValueError('Vector is too short for requested stride.')
    return indices

# Structured Python adaptations of Netlib SLATEC BLAS prologues and loop logic.
# Sources: https://netlib.org/slatec/lin/{daxpy,dasum,idamax,dswap}.f
# Authors: C. L. Lawson, R. J. Hanson, D. R. Kincaid, F. T. Krogh.
def daxpy(n,a,x,incx,y,incy):
    """DAXPY: n points, scalar a, storage vectors x/y and signed strides; returns a new y array."""
    out=list(map(real,y)); a=real(a)
    if n<=0 or a==0: return out
    for i,j in zip(stride_indices(n,incx,len(x)),stride_indices(n,incy,len(y))): out[j]=real(out[j]+a*real(x[i]))
    return out

def dasum(n,x,incx):
    """DASUM: n, x, signed increment; returns sum of selected component magnitudes (zero for n<=0)."""
    total=0.0
    for i in stride_indices(n,incx,len(x)): total+=abs(real(x[i]))
    return real(total)

def idamax(n,x,incx):
    """IDAMAX: n, x, signed increment; returns first one-based logical position of largest magnitude, zero for n<=0."""
    idx=stride_indices(n,incx,len(x))
    if not idx:return 0
    best=1; m=abs(real(x[idx[0]]))
    for k,i in enumerate(idx[1:],2):
        v=abs(real(x[i]))
        if v>m: best,m=k,v
    return best

def dswap(n,x,incx,y,incy):
    """DSWAP: n, x/y, signed increments; returns two copied storage vectors after exchange."""
    a,b=list(map(real,x)),list(map(real,y))
    for i,j in zip(stride_indices(n,incx,len(x)),stride_indices(n,incy,len(y))): a[i],b[j]=b[j],a[i]
    return a,b

def interval(a,b):
    a,b=real(a),real(b)
    if not a<b: raise ValueError('Lower bound must be less than upper bound.')
    return a,b

def bisection(f,a,b,tol,max_iter):
    """Continuous f, bracket [a,b], x-tolerance, iteration limit -> root, residual, iterations, converged."""
    a,b=interval(a,b); fa,fb=f(a),f(b); tol=real(tol); n=integer(max_iter,1,2000)
    if tol<=0: raise ValueError('Tolerance must be positive.')
    if fa==0:return a,fa,0,True
    if fb==0:return b,fb,0,True
    if (fa>0)==(fb>0):raise ValueError('Endpoint values must have opposite signs.')
    for i in range(1,n+1):
        m=a+(b-a)/2; fm=f(m)
        if fm==0 or (b-a)/2<=tol: return m,fm,i,True
        if (fa>0)==(fm>0):a,fa=m,fm
        else:b,fb=m,fm
    return m,fm,n,False

def simpson(f,a,b,n):
    """Composite Simpson; n even positive subintervals -> approximate integral."""
    a,b=interval(a,b);n=integer(n,2,10000)
    if n%2:raise ValueError('Simpson requires an even number of subintervals.')
    h=(b-a)/n
    return real(h/3*(f(a)+f(b)+math.fsum((4 if i%2 else 2)*f(a+i*h) for i in range(1,n))))

def trapezoid(f,a,b,n):
    """Composite trapezoid; n positive subintervals -> approximate integral."""
    a,b=interval(a,b); n=integer(n,1,10000);h=(b-a)/n
    return real(h*((f(a)+f(b))/2+math.fsum(f(a+i*h) for i in range(1,n))))

def rk4(f,t0,y0,t1,n):
    """Scalar IVP y'=f(t,y), initial data, final time, steps -> rows [t,y]."""
    t0,t1=interval(t0,t1); y=real(y0);n=integer(n,1,4096);h=(t1-t0)/n; rows=[[t0,y]]
    for i in range(n):
        t=t0+i*h;k1=f(t,y);k2=f(t+h/2,y+h*k1/2);k3=f(t+h/2,y+h*k2/2);k4=f(t+h,y+h*k3)
        y=real(y+h*(k1+2*k2+2*k3+k4)/6);rows.append([t0+(i+1)*h,y])
    return rows

def golden(f,a,b,tol,n):
    """Unimodal objective on interval -> argument, objective, iteration count, convergence flag."""
    a,b=interval(a,b); tol=real(tol); n=integer(n,1,2000)
    if tol<=0:raise ValueError('Tolerance must be positive.')
    r=(math.sqrt(5)-1)/2;c=b-r*(b-a);d=a+r*(b-a);fc,fd=f(c),f(d)
    i=0
    while b-a>tol and i<n:
        if fc<fd:b,d,fd=d,c,fc;c=b-r*(b-a);fc=f(c)
        else:a,c,fc=c,d,fd;d=a+r*(b-a);fd=f(d)
        i+=1
    x=(a+b)/2;return x,f(x),i,b-a<=tol

def points(data):
    a=matrix(data,max_cols=2)
    if a.shape[1]!=2 or len(a)<2:raise ValueError('Enter at least two x,y pairs.')
    a=a[a[:,0].argsort()]
    if np.any(np.diff(a[:,0])<=0):raise ValueError('x coordinates must be distinct.')
    return a[:,0],a[:,1]

def fmt(value,style='standard',digits=6):
    """Format presentation only, preserving computation precision in raw JSON."""
    x=real(value); d=integer(digits,0,15)
    if style=='fixed': return f'{x:.{d}f}'
    if style=='scientific':return f'{x:.{d}e}'
    if style=='engineering':
        if x==0:return f'{0:.{d}f}e+0'
        exponent=3*math.floor(math.log10(abs(x))/3)
        # Decimal scaling avoids underflow for subnormal binary floats.
        from decimal import Decimal
        m=Decimal(str(x)).scaleb(-exponent); rendered=f'{m:.{d}f}'
        if abs(Decimal(rendered))>=1000: exponent+=3;m=m.scaleb(-3);rendered=f'{m:.{d}f}'
        return f'{rendered}e{exponent:+d}'
    if style!='standard':raise ValueError('Unknown number format.')
    return repr(x)

def field(key,label,default,kind='number',columns=None):
    return dict(key=key,label=label,default=default,kind=kind,columns=columns)
def expression(default='sin(x)',label='Function f(x)'):return field('f',label,default,'expression')
def F(k,l,d):return field(k,l,d)
def T(k,l,d,cols):return field(k,l,d,'table',cols)
def pair(a,b):return [F('a','Lower bound',a),F('b','Upper bound',b)]
def f_from(p,vars=('x',)):return parse_expression(p['f'],vars)[0]
def result(summary,columns=None,rows=None,plot=None):return {'summary':summary,'columns':columns or [],'rows':rows or [],'plot':plot}
def line(x,y,xlabel='x',ylabel='y'):return {'type':'line','x':list(x),'y':list(y),'xlabel':xlabel,'ylabel':ylabel}
def scalar(p):return result({'Value':f_from(p,())()})
def v_pair(p):
    a=matrix(p['v'],max_cols=2)
    if a.shape[1]!=2:raise ValueError('Provide two columns.')
    return a[:,0].tolist(),a[:,1].tolist()
def axpy_menu(p):
    x,y=v_pair(p);z=daxpy(len(x),p['alpha'],x,1,y,1);return result({},['x','y','a*x+y'],list(map(list,zip(x,y,z))))
def asum_menu(p):
    x=vector(p['v']);return result({'Sum of magnitudes':dasum(len(x),x,1)})
def imax_menu(p):
    x=vector(p['v']);i=idamax(len(x),x,1);return result({'One-based index':i,'Component':x[i-1]})
def swap_menu(p):
    x,y=v_pair(p);a,b=dswap(len(x),x,1,y,1);return result({},['x after swap','y after swap'],list(map(list,zip(a,b))))
def dot(p):
    x,y=v_pair(p);return result({'Dot product':math.fsum(a*b for a,b in zip(x,y))})
def norm(p):return result({'Euclidean norm':math.hypot(*vector(p['v']))})
def linear(p):
    a=matrix(p['aug'],128,129);A,b=a[:,:-1],a[:,-1]
    if A.shape[0]!=A.shape[1]:raise ValueError('Enter n rows and n+1 columns.')
    x=np.linalg.solve(A,b);return result({'Residual infinity norm':float(np.linalg.norm(A@x-b,np.inf))},['Index','x'],[[i+1,v] for i,v in enumerate(x)])
def det(p):
    A=matrix(p['A'],128,128)
    if A.shape[0]!=A.shape[1]:raise ValueError('Square matrix required.')
    return result({'Determinant':float(np.linalg.det(A))})
def inverse(p):
    A=matrix(p['A'],128,128)
    if A.shape[0]!=A.shape[1]:raise ValueError('Square matrix required.')
    B=np.linalg.inv(A);return result({'Residual infinity norm':float(np.linalg.norm(A@B-np.eye(len(A)),np.inf))},[f'Column {j+1}' for j in range(len(A))],B.tolist())
def eig(p):
    A=matrix(p['A'],128,128)
    if A.shape[0]!=A.shape[1]:raise ValueError('Square matrix required.')
    z=np.linalg.eigvals(A);return result({},['Real part','Imaginary part'],[[v.real,v.imag] for v in z])
def svd(p):
    A=matrix(p['A'],128,128);s=np.linalg.svd(A,compute_uv=False);return result({},['Index','Singular value'],[[i+1,v] for i,v in enumerate(s)])
def roots(p):
    x,r,i,c=bisection(f_from(p),p['a'],p['b'],p['tol'],p['n']);return result({'Root':x,'Residual':r,'Iterations':i,'Converged':c})
def integ(p,method):return result({'Integral':method(f_from(p),p['a'],p['b'],p['n'])})
def diff(p):
    f=f_from(p);x,h=real(p['x']),real(p['h'])
    if h<=0 or x+h==x or x-h==x:raise ValueError('Choose a positive representable step.')
    return result({'Central first derivative':(f(x+h)-f(x-h))/(2*h),'Central second derivative':(f(x+h)-2*f(x)+f(x-h))/(h*h)})
def inter(p):
    x,y=points(p['xy']);q=real(p['q'])
    if not x[0]<=q<=x[-1]:raise ValueError('Query must lie inside data range; extrapolation not enabled.')
    return result({'Interpolated value':float(np.interp(q,x,y))},['x','y'],list(map(list,zip(x,y))),line(x,y))
def fit(p):
    x,y=points(p['xy']);degree=integer(p['degree'],1,min(10,len(x)-1));A=np.vander(x,degree+1);c,_,rank,_=np.linalg.lstsq(A,y,rcond=None)
    if rank!=degree+1:raise ValueError('Rank-deficient polynomial fit.')
    fit_y=A@c;px=np.linspace(x[0],x[-1],200);return result({'RMSE':float(np.sqrt(np.mean((fit_y-y)**2)))},['Power','Coefficient'],[[degree-i,v] for i,v in enumerate(c)],line(px,np.polyval(c,px)))
def ode(p):
    rows=rk4(f_from(p,('t','y')),p['t0'],p['y0'],p['t1'],p['n']);return result({'Final value':rows[-1][1]},['t','y'],rows,line([r[0] for r in rows],[r[1] for r in rows],'t','y'))
def opt(p):
    x,y,i,c=golden(f_from(p),p['a'],p['b'],p['tol'],p['n']);return result({'Minimum location':x,'Function value':y,'Iterations':i,'Converged':c})
def stats(p):
    x=np.array(vector(p['v']));return result({'Count':len(x),'Mean':float(x.mean()),'Median':float(np.median(x)),'Minimum':float(x.min()),'Maximum':float(x.max()),'Population std. deviation':float(x.std()),'Sample std. deviation':float(x.std(ddof=1)) if len(x)>1 else None})
def fft(p):
    x=np.array(vector(p['v']));dt=real(p['dt'])
    if dt<=0:raise ValueError('Sampling interval must be positive.')
    z=np.fft.rfft(x);f=np.fft.rfftfreq(len(x),dt);amp=abs(z);return result({},['Frequency','Real','Imaginary','Magnitude'],[[i,v.real,v.imag,a] for i,v,a in zip(f,z,amp)],line(f,amp,'Frequency','Magnitude'))
def plot2(p):
    a,b=interval(p['a'],p['b']);x=np.linspace(a,b,integer(p['n'],2,1000));f=f_from(p);y=[f(t) for t in x];return result({},['x','f(x)'],list(map(list,zip(x,y))),line(x,y))
def plot3(p):
    a,b=interval(p['a'],p['b']);c,d=interval(p['c'],p['d']);n=integer(p['n'],3,70);x=np.linspace(a,b,n);y=np.linspace(c,d,n);f=f_from(p,('x','y'));z=[[f(i,j) for i in x] for j in y];return result({'Grid rows':n,'Grid columns':n},plot={'type':'surface','x':list(x),'y':list(y),'z':z})

METHODS=OrderedDict()
def register(key,category,title,source,description,fields,handler):
    METHODS[key]={'id':key,'category':category,'title':title,'source':source,'description':description,'fields':fields,'handler':handler}

V=T('v','Vector storage',[[-2],[3],[1]],['x']); VV=T('v','Paired vectors',[[1,4],[2,5],[3,6]],['x','y']); A=T('A','Matrix',[[4,1],[1,3]],['1','2']); XY=T('xy','Data points',[[0,1],[1,3],[2,5],[3,7]],['x','y'])
register('calculator','A · Arithmetic / C · Special functions','Expression calculator','Python math','Evaluate a real expression; radians for trigonometry; gamma and error functions available.',[expression('sqrt(9)+gamma(5)','Expression')],scalar)
register('daxpy','D · Linear algebra','DAXPY: scaled vector addition','SLATEC D1A7 · adapted port','Unit-stride UI; output is a*x+y. Signed strides available through Python API.',[VV,F('alpha','Scalar a',2)],axpy_menu)
register('dasum','D · Linear algebra','DASUM: sum of magnitudes','SLATEC D1A3A · adapted port','Sum the absolute values of all vector entries.',[V],asum_menu)
register('idamax','D · Linear algebra','IDAMAX: maximum magnitude index','SLATEC D1A2 · adapted port','First one-based position of the largest absolute component.',[V],imax_menu)
register('dswap','D · Linear algebra','DSWAP: interchange vectors','SLATEC D1A5 · adapted port','Return both vectors after exchanging entries.',[VV],swap_menu)
register('dot','D · Linear algebra','Dot product','GAMS D1A4 · equivalent','Inner product of paired columns.',[VV],dot)
register('norm','D · Linear algebra','Euclidean norm','GAMS D1A3B · equivalent','L2 length of one vector.',[V],norm)
register('solve','D · Linear algebra','Solve Ax = b','GAMS D2A1 · NumPy','Dense square real linear system; final augmented column is b.',[T('aug','Augmented matrix [A | b]',[[3,1,7],[1,2,5]],['A1','A2','b'])],linear)
register('det','D · Linear algebra','Determinant','GAMS D3A1 · NumPy','Determinant of a square real matrix.',[A],det)
register('inverse','D · Linear algebra','Matrix inverse','GAMS D2A1 · NumPy','Inverse and residual of a nonsingular square matrix.',[A],inverse)
register('eig','D · Linear algebra','Eigenvalues','GAMS D4A2 · NumPy','Ordinary eigenvalues of a real square matrix; separate real/imaginary parts.',[A],eig)
register('svd','D · Linear algebra','Singular values','GAMS D6 · NumPy','Singular values of a real rectangular matrix.',[A],svd)
register('interpolate','E · Interpolation','Piecewise linear interpolation','GAMS E1 · equivalent','Sort and interpolate distinct x values; no extrapolation.',[XY,F('q','Query x',1.5)],inter)
register('fit','K · Approximation / regression','Polynomial least squares','GAMS K · NumPy','Fit polynomial degree 1–10; return coefficients and RMSE.',[XY,F('degree','Polynomial degree',1)],fit)
register('root','F · Nonlinear equations','Bisection','GAMS F1 · independent implementation','Find a root of continuous f with opposite endpoint signs.',[expression('x**2-2'),*pair(0,2),F('tol','x tolerance',1e-10),F('n','Maximum iterations',100)],roots)
register('minimum','G · Optimization','Golden-section minimum','GAMS G1A · independent implementation','Minimize a unimodal function on a bounded interval.',[expression('(x-2)**2+1'),*pair(-5,5),F('tol','Interval tolerance',1e-8),F('n','Maximum iterations',120)],opt)
register('derivative','H · Differentiation / quadrature','Central finite differences','GAMS H1 · independent implementation','Approximate first and second derivatives at x using step h.',[expression('sin(x)'),F('x','Evaluation x',0.5),F('h','Step h',0.0001)],diff)
register('trapezoid','H · Differentiation / quadrature','Composite trapezoid','GAMS H2A1A2 · independent implementation','Integrate smooth f over an interval.',[expression('sin(x)'),*pair(0,math.pi),F('n','Subintervals',1000)],lambda p:integ(p,trapezoid))
register('simpson','H · Differentiation / quadrature','Composite Simpson','GAMS H2A1A2 · independent implementation','Integrate smooth f; even number of subintervals.',[expression('sin(x)'),*pair(0,math.pi),F('n','Even subintervals',100)],lambda p:integ(p,simpson))
register('rk4','I · Differential equations','Fourth-order Runge–Kutta','GAMS I1 · independent implementation','Scalar initial-value problem; explicit fixed step, nonstiff problems.',[expression('-y','Right-hand side f(t,y)'),F('t0','Initial t',0),F('y0','Initial y',1),F('t1','Final t',2),F('n','Steps',100)],ode)
register('stats','L · Statistics','Descriptive statistics','GAMS L · NumPy','Summaries of finite sample data, with population and sample standard deviations.',[V],stats)
register('fft','J · Integral transforms','Real discrete Fourier transform','GAMS J · NumPy FFT','One-sided unnormalized DFT magnitude, real and imaginary components.',[T('v','Signal samples',[[0],[1],[0],[-1],[0],[1],[0],[-1]],['Signal']),F('dt','Sampling interval',0.25)],fft)
register('plot2','Visualization','2D function plot','Python sampling + browser Canvas','Sample real f(x) over a finite interval.',[expression('sin(x)'),*pair(-math.pi,math.pi),F('n','Sample count',201)],plot2)
register('plot3','Visualization','3D surface plot','Python sampling + browser Canvas','Sample f(x,y) on a rectangular grid; rotate wireframe in browser.',[expression('sin(x)*cos(y)','Surface f(x,y)'),*pair(-3,3),F('c','Lower y',-3),F('d','Upper y',3),F('n','Samples per axis',25)],plot3)

def menu():return [{k:v for k,v in r.items() if k!='handler'} for r in METHODS.values()]
def calculate(method,params):
    """Dispatch registered method after checking required input keys; return raw JSON-compatible result."""
    if method not in METHODS:raise ValueError('Unknown method.')
    rec=METHODS[method]
    if method in ('polfit','dpolft') and isinstance(params,dict):params={'eps':0,**params}
    if not isinstance(params,dict) or set(params)!={f['key'] for f in rec['fields']}:raise ValueError('Incorrect input fields.')
    out=rec['handler'](params)
    def clean(x):
        if isinstance(x,(np.bool_,bool)):return bool(x)
        if x is None or isinstance(x,str):return x
        if isinstance(x,(int,np.integer)):return int(x)
        if isinstance(x,(float,np.floating)):return real(x)
        if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
        if isinstance(x,(list,tuple,np.ndarray)):return [clean(v) for v in x]
        raise ValueError('Unexpected output type.')
    return clean(out)

def default_params(key):return {f['key']:f['default'] for f in METHODS[key]['fields']}

import level1
level1.register_all(sys.modules[__name__])


import quad, linpack, hermite
for family in (linpack,hermite,quad):
    family.register(sys.modules[__name__])

import series
series.register(sys.modules[__name__])

import special, extra_lin
for family in (special,extra_lin): family.register(sys.modules[__name__])

import matrix_blas, adaptive, splines
for family in (matrix_blas,adaptive,splines): family.register(sys.modules[__name__])

import spectral, factor, advanced_fn
for family in (spectral,factor,advanced_fn): family.register(sys.modules[__name__])

import singular,sparse,integral_fn,nonlinear
for family in (singular,sparse,integral_fn,nonlinear): family.register(sys.modules[__name__])

import compact_blas
compact_blas.register(sys.modules[__name__])

nonlinear.register_curve(sys.modules[__name__])

import fourier,bspline,complex_ops,extrapolate,ode_system
for family in (fourier,bspline,complex_ops,extrapolate,ode_system): family.register(sys.modules[__name__])

import curvefit,fitting32,complex_gamma,complex_cyl,bessel_sequences,weighted,pencils,selecteig,reductions,eigen24,modified,vectorband,updates,indefinite,banddrivers,conditioning,splinequad,pointpoly,zeros,panels,ordering,incomplete,relative,carlson,airy,krylov,stiff,oscillatory,complex_matrix
for family in (curvefit,fitting32,complex_gamma,complex_cyl,bessel_sequences,weighted,pencils,selecteig,reductions,eigen24,modified,vectorband,updates,indefinite,banddrivers,conditioning,splinequad,pointpoly,zeros,panels,ordering,incomplete,relative,carlson,airy,krylov,stiff,oscillatory,complex_matrix): family.register(sys.modules[__name__])
