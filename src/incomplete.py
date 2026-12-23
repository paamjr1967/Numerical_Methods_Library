'''Reduced FNLIB incomplete gamma and Amos EXINT interfaces.'''
import math as m
import numpy as np
from integral_fn import e1

OPS={'GAMI':'Lower incomplete gamma','GAMIC':'Upper incomplete gamma',
     'GAMIT':'Tricomi incomplete gamma','9GMIT':'Small-x Tricomi gamma',
     '9GMIC':'Upper gamma at nonpositive integers','9LGIC':'Log upper gamma',
     '9LGIT':'Log Tricomi gamma','EXINT':'Exponential integral sequence'}
NAMES=[]

def fraction(a,x):
    '''Return exp(x)*x**(-a)*upper_gamma(a,x) for x >= max(a,1).'''
    b=x+1-a
    c=1e300
    h=d=1/b
    for i in range(1,4097):
        num=i*(a-i)
        b+=2
        d=1/(b+num*d)
        c=b+num/c
        ratio=c*d
        h*=ratio
        if abs(ratio-1)<5e-16:return h
    raise ArithmeticError('Continued fraction failed to converge.')

def sequence(x,n,count,scaled):
    if x<0 or x>1e6 or (x==0 and n==1):
        raise ValueError('Require 0 <= x <= 1e6 and positive x for order one.')
    if x==0:return [1/(j-1) for j in range(n,n+count)]
    if x>=1:
        scale=1 if scaled else m.exp(-x)
        return [scale*fraction(1-j,x) for j in range(n,n+count)]
    u=e1(x)
    base=m.exp(-x)
    out=[]
    for j in range(1,n+count):
        if j>=n:out.append(u/base if scaled else u)
        u=(base-x*u)/j
    return out

def gamma(op,a,x):
    if op=='9GMIC':
        if not (-20<=a<=0 and a==int(a) and 1e-12<=x<=1):
            raise ValueError('Use integer a from -20 to 0 and x in [1e-12,1].')
        return x**a*sequence(x,1-int(a),1,False)[0]
    if not (1e-3<=a<=170 and 0<=x<=1e6):
        raise ValueError('Require 0.001 <= a <= 170 and 0 <= x <= 1e6.')
    if op=='9LGIC' and x<max(1,a):raise ValueError('Require x >= max(1,a).')
    if op=='9LGIT' and not 1<=x<=a:raise ValueError('Require 1 <= x <= a.')
    if op=='9GMIT' and x>1:raise ValueError('Require x <= 1.')
    if x==0:
        if op=='GAMI':return 0.
        if op=='GAMIC':return m.gamma(a)
        return 1/m.gamma(a+1)
    lg=m.lgamma(a)
    ax=a*m.log(x)
    if x>=max(a,1):
        upper=ax-x+m.log(fraction(a,x))
        if op=='9LGIC':return upper
        if op=='GAMIC':return m.exp(upper)
        lp=m.log1p(-m.exp(upper-lg))
        lt=lp-ax
    else:
        term=1.
        terms=[term]
        for j in range(1,4097):
            term*=x/(a+j)
            terms.append(term)
            if term<1e-16:break
        else:raise ArithmeticError('Gamma series failed to converge.')
        lt=m.log(m.fsum(terms))-x-m.lgamma(1+a)
        lp=lt+ax
        if op=='GAMIC':return m.gamma(a)*(-m.expm1(lp))
    if op=='GAMI':return m.exp(lg+lp)
    if op=='9LGIT':return lt
    return m.exp(lt)

for op in OPS:
    NAMES.extend([('R' if op.startswith('9') else '')+op,'D'+op])

def register(api):
    for name in NAMES:
        op=name.lstrip('RD')
        a,x={'9GMIC':(-1,.5),'9LGIC':(2,3),'9LGIT':(3,2)}.get(op,(2,.5))
        fields=[api.F('a','Shape a',a),api.F('x','Argument x',x)]
        hint={'9GMIC':'Integer a from -20 to 0 and x in [1e-12,1].',
              '9LGIC':'x >= max(1,a).','9LGIT':'1 <= x <= a.',
              '9GMIT':'0 <= x <= 1.'}.get(op,'Use positive a and nonnegative x.')
        if op=='EXINT':
            fields=[api.F('x','Argument x',1),api.F('n','First order',1),
                    api.F('m','Number of orders',5),api.F('kode','1 ordinary, 2 scaled',1)]
            hint='Use x >= 0. Order one requires positive x. Scaling multiplies by exp(x).'
        def handle(p,k=op,T=np.float64 if name.startswith('D') else np.float32):
            with np.errstate(over='raise',invalid='raise',under='ignore'):
                x=api.real(T(api.real(p['x'])))
                if k!='EXINT':
                    a=api.real(T(api.real(p['a'])))
                    return api.result({'Value':T(gamma(k,a,x))})
                n=api.integer(p['n'],1,512)
                count=api.integer(p['m'],1,128)
                scaled=api.integer(p['kode'],1,2)==2
                rows=[[n+i,T(v)] for i,v in enumerate(sequence(x,n,count,scaled))]
                return api.result({'Orders':count,'Rounded zeros':sum(int(v==0) for _,v in rows)},
                                  ['Order','Scaled E' if scaled else 'E'],rows)
        api.register(name.lower(),'C - Incomplete gamma and integrals',name+' - '+OPS[op],
                     'SLATEC adaptation - '+('double' if name.startswith('D') else 'single I/O'),hint,fields,handle)
