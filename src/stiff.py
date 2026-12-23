"""Dense DASSL helpers and an independent L-stable SDIRK2 initial-value solver."""
import math
import numpy as np
from linpack import gefa,gesl

OPS={'DAWTS':'Component error weights','DANRM':'Weighted RMS norm','DATRP':'History interpolation',
     'DAJAC':'Implicit ODE iteration matrix','DASLV':'Newton correction system'}
NAMES=[p+k for p in 'SD' for k in OPS]
G=1-1/math.sqrt(2)

def weights(y,r,a):
    if np.any(r<0) or np.any(a<0): raise ValueError('Tolerances must be nonnegative.')
    w=r*abs(y)+a
    if np.any(w<=0): raise ValueError('Each component needs a positive weight.')
    return w

def rms(v,w):
    if np.any(w<=0): raise ValueError('Weights must be positive.')
    z=v/w
    scale=max(abs(z))
    return float(scale)*math.sqrt(float(np.mean((z/scale)**2))) if scale else 0.

def interpolate(x,t,phi,psi):
    """Evaluate divided-difference history and derivative at t."""
    if len(phi)!=len(psi)+1 or np.any(psi==0): raise ValueError('Use one fewer nonzero offsets than history rows.')
    y=phi[0].copy()
    dy=np.zeros_like(y)
    c,d=1.,0.
    for j,h in enumerate(psi):
        g=(t-x+(psi[j-1] if j else 0.))/h
        d=d*g+c/h
        c*=g
        y+=c*phi[j+1]
        dy+=d*phi[j+1]
    return y,dy

def jac(f,t,y,cj):
    """Dense difference approximation of cj I - df/dy for residual y' - f."""
    value=f(t,y)
    a=np.eye(len(y),dtype=y.dtype)*cj
    for i,v in enumerate(y):
        z=y.copy()
        z[i]+=math.sqrt(np.finfo(y.dtype).eps)*max(1.,abs(v))
        a[:,i]-=(f(t,z)-value)/(z[i]-v)
    return a

def correction(a,b): return gesl(*gefa(a),b)

def stage(f,t,base,h,w):
    y=base.copy()
    for _ in range(10):
        diff=f(t,y)-(y-base)/h
        try: update=correction(jac(f,t,y,1/h),diff)
        except ValueError as exc: raise ArithmeticError('Singular Newton matrix.') from exc
        y+=update
        if rms(update,w)<.003: return y
    raise ArithmeticError('Newton iteration limit.')

def step(f,t,y,h,w):
    u=stage(f,t+G*h,y,G*h,w)
    return stage(f,t+h,y+(1-G)/G*(u-y),G*h,w)

def integrate(f,a,y,b,atol,rtol,h):
    if a==b or min(atol,h)<=0 or rtol<0: raise ValueError('Use distinct times and positive step magnitude and absolute tolerance.')
    t=a
    rows=[[t,*y,0.,0.]]
    h=math.copysign(h,b-t)
    rejects=0
    for _ in range(4096):
        last=abs(h)>=abs(b-t)
        if last: h=b-t
        if t+h/2==t: raise ValueError('Time resolution exhausted.')
        w=weights(y,rtol,atol)
        try:
            full=step(f,t,y,h,w)
            half=step(f,t,y,h/2,w)
            z=step(f,t+h/2,half,h/2,w)
            err=rms((z-full)/3,weights(np.maximum(abs(y),abs(z)),rtol,atol))
        except ArithmeticError:
            h*=.25
            rejects+=1
            continue
        if err<=1:
            t,y=b if last else t+h,z
            rows.append([t,*y,h,err])
            if t==b: return rows,rejects
        else: rejects+=1
        h*=4 if err==0 else min(4,max(.2,.9*err**(-1/3)))
    raise ValueError('4096 attempts exceeded. Check the interval, tolerances and model.')

def register(api):
    F=api.F
    def inputs():
        return [api.field('eqs','Right-hand sides, one per line','-1000*(x1-cos(t))-sin(t)\n-x2','equations'),
          api.T('start','State vector',[[1],[1]],['Value']),F('t','Initial time',0)]
    def model(p,T):
        y=api.matrix(p['start'],8,1).astype(T).ravel()
        names=tuple('x'+str(i+1) for i in range(len(y)))
        funcs=[api.parse_expression(line,('t',)+names)[0] for line in p['eqs'].splitlines() if line.strip()]
        if len(funcs)!=len(y): raise ValueError('One derivative per component required.')
        return y,names,lambda t,v:np.array([fn(t,*v) for fn in funcs],dtype=T)
    def stiff(p):
        y,names,f=model(p,np.float64)
        j=api.integer(p['component'],1,len(y))
        with np.errstate(over='raise',invalid='raise',divide='raise'):
            rows,rejected=integrate(f,api.real(p['t']),y,api.real(p['end']),api.real(p['atol']),api.real(p['rtol']),api.real(p['h']))
        return api.result({'Accepted':len(rows)-1,'Rejected':rejected,**dict(zip(names,rows[-1][1:-2]))},
           ['Time',*names,'Step','Error ratio'],rows,api.line([r[0] for r in rows],[r[j] for r in rows],'Time',names[j-1]))
    api.register('stiff_system','I · Differential equations','Stiff systems · adaptive SDIRK2','Independent implicit Runge-Kutta',
        'Explicit right-hand sides using t and x1 through x8. Ordinary differential equations only.',
        inputs()+[F('end','Final time',1),F('h','Starting step magnitude',.05),F('rtol','Relative tolerance',1e-5),
                  F('atol','Absolute tolerance',1e-7),F('component','Plot component',1)],stiff)
    for name in NAMES:
        op=name[1:]
        if op=='DAWTS': fields=[api.T('data','Component tolerances',[[1,.001,.0001],[0,.001,.0001]],['State','Relative','Absolute'])]
        elif op=='DANRM': fields=[api.T('data','Vector and weights',[[3,1],[4,2]],['Value','Weight'])]
        elif op=='DATRP': fields=[api.T('A','History by level',[[1,2],[2,4],[1,2]],['1','2']),
           api.T('psi','Cumulative time offsets',[[1],[2]],['Offset']),F('x','Reference time',0),F('t','Query time',-.5)]
        elif op=='DAJAC': fields=inputs()+[F('cj','Derivative multiplier',10)]
        else: fields=[api.T('aug','Iteration matrix and residual',[[4,1,6],[1,3,7]],['A1','A2','b'])]
        def handle(p,op=op,T=np.float64 if name[0]=='D' else np.float32):
            if op in ('DAWTS','DANRM'):
                n=3 if op=='DAWTS' else 2
                z=api.matrix(p['data'],4096,n).astype(T)
                if z.shape[1]!=n: raise ValueError('Check column count.')
                if n==2: return api.result({'Weighted RMS':rms(*z.T)})
                return api.result({},['Weight'],weights(*z.T)[:,None].tolist())
            if op=='DATRP':
                z=api.matrix(p['A'],6,128).astype(T)
                v=api.matrix(p['psi'],5,1).astype(T).ravel()
                y,d=interpolate(T(api.real(p['x'])),T(api.real(p['t'])),z,v)
                return api.result({},['Value','Derivative'],np.column_stack([y,d]).tolist())
            if op=='DAJAC':
                y,labels,f=model(p,T)
                a=jac(f,api.real(p['t']),y,T(api.real(p['cj'])))
                return api.result({},list(labels),a.tolist())
            z=api.matrix(p['aug'],128,129).astype(T)
            if z.shape[1]!=len(z)+1: raise ValueError('Supply a square matrix and right side.')
            return api.result({},['Correction'],correction(z[:,:-1],z[:,-1])[:,None].tolist())
        api.register(name.lower(),'I · Differential equations',name+' · '+OPS[op],
          'SLATEC DASSL helper · '+('double' if name.startswith('D') else 'single storage'),
          'Reduced dense interface. See the manual for input conventions.',fields,handle)
