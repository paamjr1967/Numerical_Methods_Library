from compare import *
seen,rec=pickle.load(open('/tmp/trace_all.pkl','rb'))
SKIP={'xermsg','xerprn','xersve','xgetua','xsetf','xsetun','xsetua','xermax','xerclr','xerdmp','xercnt','numxer','j4save','fdump','xerhlt','xgetf','xerbla','r1mach','d1mach','i1mach','rand','rgauss','runif'}
def ok(n):
    c=CAT.get(n); return c and n not in SKIP and c['ret'] not in('C','S') and all(a['k']!='f' and a['t']!='S' for a in c['args'])
names=[n for n in sorted(rec) if ok(n)]
lo,step=int(sys.argv[1]),int(sys.argv[2]); res=open('/tmp/replay%d.txt'%lo,'a'); done={l.split()[0] for l in open('/tmp/replay%d.txt'%lo)}
for n in names[lo::step]:
    if n in done: continue
    res.write(n+' START\n'); res.flush(); w=0; k=0
    for r in rec[n][:6]:
        if any(x[0]!='d' for x in r['in']): continue
        args=[(a['t'],x[1]) for a,x in zip(CAT[n]['args'],r['in'])]
        try:
            signal.alarm(8); e,_=compare(n,args); signal.alarm(0); w=max(w,e); k+=1
        except BaseException as ex: signal.alarm(0); res.write('%s ERR %s %s\n'%(n,type(ex).__name__,str(ex)[:60]))
    res.write('%s DONE %d %.2e\n'%(n,k,w)); res.flush()
