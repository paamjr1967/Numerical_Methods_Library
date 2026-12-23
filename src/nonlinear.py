"""Reduced MINPACK interfaces. Forward differences, dogleg and damped least squares."""
import math
import numpy as np

PAIRS={'FDJAC1':'DFDJC1','FDJAC3':'DFDJC3','CHKDER':'DCKDER','DOGLEG':'DDOGLG',
       'SNSQ':'DNSQ','SNSQE':'DNSQE','SNLS1':'DNLS1','SNLS1E':'DNLS1E'}
MAP={k:op for op,d in PAIRS.items() for k in (op,d)}
NAMES=list(MAP)
TITLE=dict(FDJAC1='Square Jacobian',FDJAC3='Rectangular Jacobian',CHKDER='Check a supplied Jacobian',
 DOGLEG='Trust-region dogleg step',SNSQ='Hybrid root solver',SNSQE='Hybrid roots with defaults',
 SNLS1='Damped nonlinear least squares',SNLS1E='Nonlinear fit with defaults')

def jacobian(f,x,y):
    """Residual rows, variable columns. Reuse the base evaluation."""
    h=np.sqrt(np.finfo(x.dtype).eps)*np.where(x==0,1,abs(x))
    j=np.empty((len(y),len(x)),dtype=x.dtype)
    for i,t in enumerate(h):
        z=x.copy()
        z[i]+=t
        j[:,i]=(f(z)-y)/t
    return j

def check(f,x,y,j):
    """Directional consistency indicators. A low score may also mean cancellation."""
    eps=np.finfo(x.dtype).eps
    h=np.sqrt(eps)
    scale=np.where(x==0,1,abs(x))
    z=f(x+h*scale)
    delta=abs((z-y)-h*(j@scale))
    scores=[]
    for a,b,c in zip(y,z,delta):
        t=c/(abs(a)+abs(b)) if a and b and abs(b-a)>=100*eps*abs(a) else 1.
        scores.append(1. if t<=eps else 0. if t>=h else math.log(t/h)/math.log(h))
    return scores

def dogleg(j,y,radius):
    """Minimize the linearized residual on the path from steepest descent to Newton."""
    if radius<=0: raise ValueError('Positive radius required.')
    p=np.linalg.lstsq(j,-y,rcond=None)[0]
    if np.linalg.norm(p)<=radius: return p
    g=-(j.T@y)
    ng=np.linalg.norm(g)
    if ng==0: return np.zeros_like(g)
    g/=ng
    v=j@g
    step=ng/(v@v)
    if step>=radius: return radius*g
    c=step*g
    d=p-c
    b=c@d
    return c+((math.sqrt(b*b+(d@d)*(radius**2-c@c))-b)/(d@d))*d

def optimize(f,x,fit,tol,limit,param):
    """Return iterate, residual, status and norm history. No unconverged success flag."""
    if tol<=0 or param<=0: raise ValueError('Tolerance and starting scale must be positive.')
    y=f(x)
    norm=np.linalg.norm
    history=[float(norm(y))]
    status='Iteration limit'
    for _ in range(limit):
        if history[-1]<=tol:
            status='Residual tolerance met'
            break
        j=jacobian(f,x,y)
        gradient=norm(j.T@y,np.inf)
        if gradient<=tol*max(1.,history[-1]):
            status='Stationary fit' if fit else 'Stalled above tolerance'
            break
        if fit:
            aug=np.vstack((j,np.eye(len(x),dtype=x.dtype)*math.sqrt(param)))
            p=np.linalg.lstsq(aug,np.r_[-y,np.zeros_like(x)],rcond=None)[0]
        else: p=dogleg(j,y,param)
        z=(x+p).astype(x.dtype)
        predicted=float(y@y-(y+j@p)@(y+j@p))
        try: trial=f(z)
        except (ArithmeticError,ValueError): trial=None
        ratio=float(y@y-trial@trial)/predicted if trial is not None and predicted>0 else -1.
        if fit:
            if ratio<.25: param*=4
            elif ratio>.75: param=max(1e-25,param/3)
        elif ratio<.25: param*=.25
        elif ratio>.75 and norm(p)>.8*param: param*=2
        if ratio>1e-4:
            x,y=z,trial
        history.append(float(norm(y)))
        if history[-1]<=tol:
            status='Residual tolerance met'
            break
        if norm(p)<=tol*(1+norm(x)) or param>1e25:
            status='Step below threshold' if fit else 'Stalled above tolerance'
            break
    return x,y,status,history

def register(api):
    for name,op in MAP.items():
        T=np.float64 if name.startswith('D') else np.float32
        fit=op.startswith('SNLS')
        rect=fit or op=='FDJAC3'
        solver=op.startswith('SN')
        fields=[api.field('eqs','Residuals, one expression per line','x+y-3\nx-y-1\n2*x+y-5.2' if rect else 'x^2+y^2-5\nx-y-1','equations'),
            api.T('start','Initial values in variable order',[[1.5],[.5]],['Value'])]
        if op=='CHKDER':
            fields[0]['default']='x^2+y^2-5\nx+y-1'
            fields.append(api.T('A','Proposed Jacobian',[[3,1],[1,1]],['x','y']))
        if solver: fields.append(api.F('tol','Tolerance',1e-4 if T==np.float32 else 1e-9))
        if solver and not op.endswith('E'):
            fields.extend([api.F('limit','Maximum iterations',100),api.F('param','Initial damping' if fit else 'Initial radius',.001 if fit else 1.)])
        if op=='DOGLEG': fields.append(api.F('param','Radius',1.))
        def handle(p,op=op,fit=fit,solver=solver,T=T):
            x=api.matrix(p['start'],12,1).astype(T).ravel()
            n=len(x)
            lines=[s.strip() for s in p['eqs'].splitlines() if s.strip()]
            if not n<=len(lines)<=32: raise ValueError('Use 1 to 32 residuals and at least as many equations as unknowns.')
            if op in ('SNSQ','SNSQE','FDJAC1') and len(lines)!=n: raise ValueError('One residual per unknown required.')
            names=tuple('x'+str(i+1) for i in range(n))
            aliases=('x','y','t')[:n]
            funcs=[api.parse_expression(s,names+aliases)[0] for s in lines]
            def f(w): return np.array([fun(*w,*w[:3]) for fun in funcs],dtype=T)
            with np.errstate(over='raise',invalid='raise',divide='raise'):
                y=f(x)
                if op=='CHKDER':
                    j=api.matrix(p['A'],32,12).astype(T)
                    if j.shape!=(len(y),n): raise ValueError('Expected one row per residual and one column per variable.')
                    return api.result({},['Residual','Score'],[[i+1,v] for i,v in enumerate(check(f,x,y,j))])
                if not solver:
                    j=jacobian(f,x,y)
                    if op=='DOGLEG':
                        d=dogleg(j,y,api.real(p['param']))
                        return api.result({'Step length':np.linalg.norm(d)},['Index','Step','New point'],[[i+1,a,b] for i,(a,b) in enumerate(zip(d,x+d))])
                    return api.result({},list(names),j.tolist())
                z,r,status,h=optimize(f,x,fit,api.real(p['tol']),api.integer(p.get('limit',100),1,300),api.real(p.get('param',.001 if fit else 1)))
                return api.result({'Status':status,'Iterations':len(h)-1,'Residual norm':h[-1],'Sum of squares':float(r@r)},
                        ['Variable','Value'],[[i+1,v] for i,v in enumerate(z)],api.line(range(len(h)),h,'Iteration','Residual norm') if len(h)>1 else None)
        api.register(name.lower(),'F · Nonlinear equations and fitting',name+' · '+TITLE[op],'SLATEC / MINPACK · '+('double' if T==np.float64 else 'single'),
            'Use x1, x2, ... or x, y, t for the first three unknowns. Enter left minus right without an equals sign.',fields,handle)


def register_curve(api):
    def handle(p):
        data=api.matrix(p['xy'],512,2)
        a=api.matrix(p['start'],8,1).ravel()
        if data.shape[1]!=2 or len(data)<len(a): raise ValueError('Enter x,y pairs, at least one per parameter.')
        x,y=data.T
        model=api.parse_expression(p['f'],('x',)+tuple('x'+str(i+1) for i in range(len(a))))[0]
        def residual(w):
            return np.array([model(t,*w) for t in x])-y
        with np.errstate(over='raise',invalid='raise',divide='raise'):
            w,r,status,h=optimize(residual,a,True,api.real(p['tol']),api.integer(p['limit'],1,200),.001)
            order=np.argsort(x)
            plot=api.line(x[order],(y+r)[order],'x','Fitted value') if len(x)>1 else None
            info={'Status':status,'Iterations':len(h)-1,'RMSE':h[-1]/math.sqrt(len(x))}
            info.update({'x'+str(i+1):v for i,v in enumerate(w)})
            return api.result(info,['x','Observed','Fitted','Observed - fitted'],np.column_stack((x,y,y+r,-r)).tolist(),plot)
    api.register('curve_fit','F \u00b7 Nonlinear equations and fitting','Fit a model to a point table',
        'Independent interface / damped least squares','Use x for the input and x1 through x8 for the parameters. One starting value per parameter.',
        [api.expression('x1*exp(x2*x)','Model'),api.T('xy','Observations',[[0,2],[1,4],[2,8],[3,16]],['x','y']),
        api.T('start','Parameter estimates',[[1],[.5]],['Value']),api.F('tol','Tolerance',1e-9),api.F('limit','Maximum iterations',100)],handle)
