"""Fullerton real Airy functions. Coefficients from Netlib SLATEC FNLIB."""
import math as m
import json
from pathlib import Path
import numpy as np
from series import evaluate

CO=json.loads(Path(__file__).with_name('airy_coeff.json').read_text())
NAMES=['AI','AIE','BI','BIE','DAI','DAIE','DBI','DBIE','D9AIMP']

def cs(key,z):
    return float(evaluate(CO[key],max(-1.,min(1.,z)),np.float64))

def phase(x):
    """Amplitude and phase in radians for x <= -1."""
    if not -1e9<=x<=-1: raise ValueError('Use -1e9 <= x <= -1. Large negative arguments lose phase accuracy.')
    if x<=-4: i,z='0',128/x**3+1
    elif x<=-2: i,z='1',(128/x**3+9)/7
    else: i,z='2',(16/x**3+9)/7
    root=m.sqrt(-x)
    return m.sqrt((.3125+cs('AM2'+i,z))/root),m.pi/4-x*root*(-.625+cs('ATH'+i,z))

def airy(x,bi=False,scaled=False):
    if x<-1:
        a,t=phase(x)
        return a*(m.sin(t) if bi else m.cos(t))
    s=m.sqrt(max(0.,x))
    e=(2/3)*x*s
    if x<=1:
        z=x**3
        v=.625+cs('BIF',z)+x*(.4375+cs('BIG',z)) if bi else .375+cs('AIF',z)-x*(.25+cs('AIG',z))
        return v*m.exp(-e if bi else e) if scaled else v
    if bi and x<=2:
        z=(2*x**3-9)/7
        v=1.125+cs('BIF2',z)+x*(.625+cs('BIG2',z))
        return v*m.exp(-e) if scaled else v
    if x<=4:
        z=8.750690570848435/x/s-2.093836321356054 if bi else (16/x/s-9)/7
        key='BIP1' if bi else 'AIP1'
    else: key,z=('BIP2' if bi else 'AIP2'),16/x/s-1
    v=((.625 if bi else .28125)+cs(key,z))/m.sqrt(s)
    if scaled: return v
    return m.exp(m.log(v)+e) if bi else v*m.exp(-e)

def register(api):
    for name in NAMES:
        op=name.removeprefix('D')
        title='Airy amplitude and phase' if op=='9AIMP' else ('Scaled ' if op.endswith('E') else '')+'Airy '+op[:2].capitalize()
        def handle(p,op=op,T=np.float64 if name.startswith('D') else np.float32):
            with np.errstate(over='raise',invalid='raise'):
                x=api.real(T(api.real(p['x'])))
                if op=='9AIMP':
                    a,t=phase(x)
                    return api.result({'Amplitude':a,'Phase (rad)':t})
                return api.result({'Value':T(airy(x,op.startswith('B'),op.endswith('E')))})
        api.register(name.lower(),'C · Airy functions',name+' · '+title,'SLATEC FNLIB · '+('double' if name.startswith('D') else 'single I/O'),
         'Use x <= -1.' if op=='9AIMP' else 'Scaling applies only for positive x. Negative arguments below -1e9 are excluded.',
         [api.F('x','Argument x',-2 if op=='9AIMP' else 1)],handle)
