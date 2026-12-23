"""Initial step selection and independent vector extension of the Fehlberg solver."""
import numpy as np
import math
NAMES=['HVNRM','DHVNRM','HSTART','DHSTRT']

def norm(v):
    return float(np.max(np.abs(v)))

def initial(f,a,y,b,tol,order,T):
    """Estimate signed initial step with time and state perturbations."""
    if a==b or tol<=0: raise ValueError('Use distinct times and a positive tolerance.')
    eps=float(np.finfo(T).eps)
    rel=eps**.375
    length=abs(b-a)
    da=math.copysign(max(min(rel*abs(a),length),100*eps*abs(a)) or rel*length,b-a)
    u=f(a,y)
    v=f(a+da,y)
    time=norm(v-u)/abs(da)
    bound=max(norm(v),norm(u))
    dy=math.copysign(rel*(norm(y) or 1),b-a)
    direction=u if norm(u) else np.ones_like(y)
    state=0.
    for t,base in [(a,u),(a+da,v),(a,u)][:min(3,len(y)+1)]:
        test=f(t,y+dy*(direction/norm(direction)))
        diff=test-base
        bound=max(bound,norm(test))
        state=max(state,norm(diff)/abs(dy))
        direction=np.copysign(np.where(diff==0,norm(diff) or 1,abs(diff)),np.where(u==0,test,u))
    curvature=math.sqrt(time+state*bound)
    scale=tol**(1/(order+1))
    h=min(length,scale/curvature if curvature else scale/bound if bound else length*scale)
    if state: h=min(h,1/state)
    return math.copysign(min(length,max(h,100*eps*abs(a))),b-a)

def integrate(f,a,y,b,tol):
    """Adaptive fifth-order vector solution with component-wise scaled local differences."""
    h=initial(f,a,y,b,tol,4,np.float64)
    t=a
    rows=[[a,*y,0.,0.]]
    rejected=0
    for _ in range(4096):
        last=abs(h)>=abs(b-t)
        if last: h=b-t
        if t+h==t: raise ValueError('Step below time resolution.')
        k1=f(t,y)
        k2=f(t+h/4,y+h*k1/4)
        k3=f(t+3*h/8,y+h*(3*k1+9*k2)/32)
        k4=f(t+12*h/13,y+h*(1932*k1-7200*k2+7296*k3)/2197)
        k5=f(t+h,y+h*(8341*k1-32832*k2+29440*k3-845*k4)/4104)
        k6=f(t+h/2,y+h*(-6080*k1+41040*k2-28352*k3+9295*k4-5643*k5)/20520)
        z=y+h*(902880*k1+3953664*k3+3855735*k4-1371249*k5+277020*k6)/7618050
        delta=h*(-2090*k1+22528*k3+21970*k4-15048*k5-27360*k6)/752400
        ratio=norm(delta/(tol*(1+np.maximum(abs(y),abs(z)))))
        if ratio<=1:
            t,y=b if last else t+h,z
            rows.append([t,*z,h,ratio])
            if t==b: return rows,rejected
        else: rejected+=1
        h*=5 if ratio==0 else max(.1,min(5,.9*ratio**(-.2)))
    raise ValueError('4096 attempts exceeded. Check stiffness and tolerances.')

def register(api):
    F=api.F
    for name in NAMES:
        is_norm=name.endswith('NRM')
        fields=[api.T('v','Vector',[[-4],[3]],['Value'])] if is_norm else [
            api.expression('-y','Derivative f(t,y)'),F('a','Initial time',0),F('y','Initial value',1),
            F('b','Target time',2),F('tol','Local tolerance',1e-6),F('order','Method order',4)]
        def handle(p,is_norm=is_norm,T=np.float64 if name.startswith('D') else np.float32):
            if is_norm: return api.result({'Infinity norm':norm(api.matrix(p['v'],4096,1).astype(T))})
            f=api.f_from(p,('t','y'))
            h=initial(lambda t,y:np.array([f(t,y[0])],T),api.real(p['a']),np.array([api.real(p['y'])],T),
                   api.real(p['b']),api.real(p['tol']),api.integer(p['order'],1,12),T)
            return api.result({'Suggested signed step':h})
        api.register(name.lower(),'I · Differential equations',name+' · '+('Vector infinity norm' if is_norm else 'Initial step estimate'),
                     'SLATEC · '+('double' if name.startswith('D') else 'single storage'),
                     'One component per row.' if is_norm else 'Scalar estimate for nonstiff initial-value problems.',fields,handle)

    def system(p):
        lines=[line.strip() for line in p['eqs'].splitlines() if line.strip()]
        y=api.matrix(p['start'],12,1).ravel()
        if len(y)!=len(lines): raise ValueError('Supply one derivative per initial value.')
        labels=['x'+str(i+1) for i in range(len(y))]
        funcs=[api.parse_expression(line,tuple(['t']+labels))[0] for line in lines]
        def f(t,v): return np.array([fun(t,*v) for fun in funcs])
        j=api.integer(p['component'],1,len(y))
        with np.errstate(over='raise',invalid='raise',divide='raise'):
            rows,reject=integrate(f,api.real(p['a']),y,api.real(p['b']),api.real(p['tol']))
        return api.result({'Accepted':len(rows)-1,'Rejected':reject,**dict(zip(labels,rows[-1][1:-2]))},
            ['Time',*labels,'Step','Error ratio'],rows,api.line([r[0] for r in rows],[r[j] for r in rows],'Time',labels[j-1]))
    api.register('rk_system','I · Differential equations','Coupled differential equations · RKF45',
        'Independent vector extension','One derivative per line. Use t and x1 through x12. Nonstiff systems only.',
        [api.field('eqs','Right-hand sides','x2\n-x1','equations'),api.T('start','Initial state',[[1],[0]],['Value']),
        F('a','Initial time',0),F('b','Final time',2*math.pi),F('tol','Absolute and relative tolerance',1e-8),
        F('component','Component to plot',1)],system)
