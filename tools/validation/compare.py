import re, ctypes as C, json, pickle, sys, math, importlib, copy, signal, os
sys.path.insert(0, '../../src'); from nmlib import _rt
CAT=json.load(open('../../src/nmlib/data/catalog.json'))
F=C.CDLL('fort/libslatec.so', mode=os.RTLD_LAZY); F8=C.CDLL('fort/libslatec8.so', mode=os.RTLD_LAZY)
class c8(C.Structure): _fields_=[('r',C.c_float),('i',C.c_float)]
CT={'I':C.c_int,'R':C.c_double,'D':C.c_double,'L':C.c_int}
def tof(t,v):
    if t=='C':
        a=(C.c_double*(2*len(v)+800))(); 
        for i,z in enumerate(v): z=complex(z); a[2*i]=z.real; a[2*i+1]=z.imag
        return a
    a=(CT[t]*(len(v)+400))()
    for i,x in enumerate(v): a[i]=CT[t](int(x) if t in 'IL' else float(x)).value
    return a
def fcall(n,args):
    """args: list of (type, list)"""
    c=CAT[n]; single=c['ret'] in ('R','C') or any(a['t'] in 'RC' for a in c['args']); fn=getattr(F8 if single else F,n+'_'); bufs=[tof(t,v) for t,v in args]; fn.restype=CT[c['ret']] if c['ret'] else None
    r=fn(*[C.byref(b) for b in bufs]); out=[]
    for (t,v),b in zip(args,bufs):
        out.append([complex(b[2*i],b[2*i+1]) for i in range(len(v))] if t=='C' else [b[i] for i in range(len(v))])
    return r,out
def pcall(n,args):
    f=getattr(importlib.import_module('nmlib.routines.'+n),n); st=[(list(v)+[0]*400,0) for t,v in args]
    r=f(*st); return r,[s[0][:len(v)] for s,(t,v) in zip(st,args)]
def err(t,a,b):
    """max abs difference scaled by the largest reference magnitude"""
    m=0; s=0
    for x,y in zip(a,b):
        if x!=x and y!=y: continue
        if abs(y)>1e300 : continue
        d=abs(x-y); m=max(m,d if d==d else math.inf); s=max(s,abs(y))
    return m/s if s else m
INTINREAL=re.compile(r'^(D|R|C)?(EZ)?(FFT|COSQ|COST|SINQ|SINT)I1?$|^(EZFFT1|CFFTI1|RFFTI1)$')
def compare(n,args):
    rf,of=fcall(n,args); rp,op=pcall(n,args)
    if INTINREAL.match(n.upper()):
        # the factor table holds integers inside REAL storage: compare the trigonometric part and the 15 table entries as integers
        N=args[0][1][0]
        for j,a in enumerate(CAT[n]['args']):
            if a['n']=='IFAC': of[j]=of[j][:2+int(of[j][1])]; op[j]=op[j][:2+int(op[j][1])]
            elif a['n']=='WSAVE':
                want={'COS':-1,'SIN':1}.get(n.upper()[:3],0)*(n in ('costi','sinti'))+N
                k=2*N if n=='rffti' else next(i for i in range(len(op[j])-1) if type(op[j][i]) is int and op[j][i]==want and type(op[j][i+1]) is int and 0<op[j][i+1]<14)
                import struct
                def ints(v): return list(struct.unpack('%di'%(2*8),struct.pack('8d',*v[k:k+8])))
                iv=ints(of[j]); q=iv[:2+iv[1]] if 0<iv[1]<14 else iv
                pv=[int(z) for z in op[j][k:k+len(q)]]
                if q!=pv: return 1.0,(rf,of,rp,op)
                of[j]=of[j][:k]; op[j]=op[j][:k]
    e=0 if rf is None else err(CAT[n]['ret'],[rp],[rf]) 
    return max([e]+[err(t,p,f) for (t,_),p,f in zip(args,op,of)]),(rf,of,rp,op)
class TO(Exception): pass
def alarm(*a): raise TO
signal.signal(signal.SIGALRM,signal.SIG_DFL)
F.xsetf_(C.byref(C.c_int(0))); F8.xsetf_(C.byref(C.c_int(0)))
importlib.import_module('nmlib.routines.xsetf').xsetf(([0],0))
