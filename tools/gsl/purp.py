import os as _os
HERE = _os.path.dirname(_os.path.abspath(__file__)); HOME = _os.path.abspath(_os.environ.get('GSL_HOME', 'gsl-2.9')); W = _os.path.abspath(_os.environ.get('GSL_WORK', 'gsl-work'))
import re,json,glob
S=json.load(open(W + '/sig.json')); auto=json.load(open(W + '/auto.json')); P={}
for h in glob.glob(HOME + '/specfunc/gsl_sf_*.h'):
    t=open(h).read(); t=t[t.find('__BEGIN_DECLS\n\n'):] ; cur=''
    for m in re.finditer(r'/\*(.*?)\*/|\b(gsl_sf_\w+)\s*\(',t,re.S):
        if m.group(1) is not None: cur=m.group(1)
        elif cur is not None: P.setdefault(m.group(2),' '.join(re.sub(r'^\s*\* ?','',l).strip() for l in cur.split('\n')).strip())
json.dump(P,open(W + '/purp.json','w'))
if __name__=='__main__':
    sf=[a for a in auto if a.startswith('gsl_sf')]; print(len(sf)); 
    for a in sf: print(a[7:]+'('+','.join(p[0]+':'+p[1][0] for p in S[a]['p'])+') | '+P.get(a,'---')[:110])
    print([a for a in auto if not a.startswith('gsl_sf')])
