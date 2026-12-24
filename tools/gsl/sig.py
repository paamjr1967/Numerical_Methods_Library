import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__)); HOME = _os.path.abspath(_os.environ.get('GSL_HOME', 'gsl-2.9')); W = _os.path.abspath(_os.environ.get('GSL_WORK', 'gsl-work'))
import sys,re,json,pickle,glob; sys.path.insert(0,HERE); from gen import *
own,L=pickle.load(open(W + '/own.pkl','rb')); doc=set(open(HERE + '/documented.txt').read().split())   # functions described in the reference manual
S={}
for f in L:
    ast=load(f); u=Unit(f,ast,own); 
    want=[n for n in ast.ext if isinstance(n,A.FuncDef) and own.get(n.decl.name)==f and n.decl.name.startswith('gsl_')]
    if not want: continue
    for n in ast.ext:
        if isinstance(n,A.Typedef): u.typedef(n)
        elif isinstance(n,A.Decl) and n.name is None: u.sc=None; u.typ(n.type)
        elif isinstance(n,A.FuncDef) and n in want:
            u.sc=None; u.sp={}; t=u.typ(n.decl.type); ps=[]
            def nm(p,ty):
                q=p.type; con=False
                if isinstance(q,(A.PtrDecl,A.ArrayDecl)):
                    r=q.type; con='const' in (getattr(r,'quals',None) or [])
                ns=[]; r=q
                while not isinstance(r,A.IdentifierType) and hasattr(r,'type'): r=r.type
                base=' '.join(r.names) if isinstance(r,A.IdentifierType) else getattr(r,'name','?') or '?'
                k='F' if isinstance(q,A.PtrDecl) and isinstance(q.type,A.FuncDecl) else 'v'
                return [p.name,base+('*' if ty[0]=='p' else ''),int(con)]
            for p,ty in zip([p for p in (n.decl.type.args.params if n.decl.type.args else []) if isinstance(p,A.Decl)],t[2]): ps.append(nm(p,ty))
            r=n.decl.type.type; q=r
            while not isinstance(q,A.IdentifierType) and hasattr(q,'type'): q=q.type
            rt=(' '.join(q.names) if isinstance(q,A.IdentifierType) else '?')+('*' if isinstance(r,A.PtrDecl) else '')
            S[n.decl.name]=dict(f=f,r=rt,p=ps,doc=n.decl.name in doc)
json.dump(S,open(W + '/sig.json','w'))
SC={'double','int','unsigned int','size_t','gsl_complex','gsl_mode_t','unsigned long int','unsigned long','long int'}
auto=[k for k,s in S.items() if s['doc'] and s['r'] in SC|{'gsl_sf_result'} and all(p[1] in SC for p in s['p']) and s['p']]
print(len(S),'auto',len(auto)); 
import collections; g=collections.defaultdict(list)
for k,s in S.items():
    if s['doc'] and k not in auto and s['f'].split('/')[0] not in ('vector','matrix','block') and not re.search('_(free|alloc|calloc)$|_int_|_uint_',k): g[s['f'].split('/')[0]].append(k.replace('gsl_','',1)+'('+','.join((p[1].replace('gsl_','').replace('double*','d*')+('c' if p[2] else '')) for p in s['p'])+')')
json.dump(auto,open(W + '/auto.json','w'))
for d in g:
    if d!='specfunc': print('##',d,' '.join(g[d]))
