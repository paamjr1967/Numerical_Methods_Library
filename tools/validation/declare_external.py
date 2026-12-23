import re, sys, json, glob, os
GNU = set('BESJ0 BESJ1 BESJN BESY0 BESY1 BESYN DBESJ0 DBESJ1 DBESY0 DBESY1 ERF ERFC DERF DERFC GAMMA DGAMMA ALGAMA DLGAMA LGAMMA ACOSH ASINH ATANH DACOSH DASINH DATANH RAND SRAND COT DCOT CBRT E1 SECOND FDATE'.split())
cat = json.load(open('../../src/nmlib/data/docs.json')); n = 0
for f in glob.glob('fort/*.f'):
    b = os.path.basename(f)[:-2]; t = open(f, errors='replace').read(); c = [x.upper() for x in cat.get(b, {}).get('calls', []) if x.upper() in GNU]
    seen = set(re.findall(r'[A-Z0-9]+', ' '.join(re.findall(r'^ {6,}EXTERNAL (.*)$', t, re.M)))); c = [x for x in c if x not in seen]
    if c:
        L = t.split('\n'); i = next(k for k, l in enumerate(L) if l[:1] not in 'Cc*' and re.search(r'(SUBROUTINE|FUNCTION)', l)) + 1
        while L[i][:1] not in 'Cc*' and len(L[i]) > 5 and L[i][5] not in ' 0': i += 1
        k = max([i] + [j + 1 for j in range(i, len(L)) if L[j][:1] not in 'Cc*' and L[j].strip().startswith('IMPLICIT')])
        L.insert(k, '      EXTERNAL ' + ', '.join(c)); t = '\n'.join(L)
        for d in ('fort', 'fort/so', 'fort/so8'): open(d + '/' + b + '.f', 'w').write(t)
