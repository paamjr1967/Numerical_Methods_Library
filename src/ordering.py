'''SLATEC sorting and permutation interfaces with stable Python sorting.'''
import numpy as np

NAMES=[t+op for op in ('SORT','PSORT','PPERM') for t in ('SDI' if op=='SORT' else 'SDIH')]

def register(api):
    def run(name,p):
        kind,op=name[0],name[1:]
        def cast(v):
            if kind=='I':return api.integer(v,-2147483648,2147483647)
            if kind=='S':
                with np.errstate(over='raise'):return api.real(np.float32(v))
            return api.real(v)
        if kind=='H':
            if not isinstance(p['data'],str):raise ValueError('Enter one label per line.')
            x=p['data'].splitlines()
            if not 1<=len(x)<=api.MAX_ROWS or any(not s.strip() or len(s)>128 or '\t' in s for s in x):
                raise ValueError('Use nonempty labels up to 128 characters without tabs.')
        else:
            a=api.matrix(p['data'])
            if a.shape[1]!=(2 if op=='SORT' else 1):raise ValueError('Check the number of columns.')
            x=list(map(cast,a[:,0]))
        n=len(x)
        if op=='PPERM':
            perm=api.matrix(p['perm'])
            if perm.shape!=(n,1):raise ValueError('Enter one index per row.')
            idx=[api.integer(v,1,n)-1 for v in perm[:,0]]
            if len(set(idx))!=n:raise ValueError('Each index must occur exactly once.')
            cols=['Source row','Reordered value']
            rows=[[j+1,x[j]] for j in idx]
        else:
            flag=api.integer(p['flag'],-2,2)
            if not flag:raise ValueError('Choose 1, 2, -1 or -2.')
            idx=sorted(range(n),key=x.__getitem__,reverse=flag<0)
            if op=='SORT':
                y=list(map(cast,a[:,1]))
                cols=['Sorted X','Paired Y' if abs(flag)==2 else 'Original Y','Source row of X']
                rows=[[x[j],y[j if abs(flag)==2 else i],j+1] for i,j in enumerate(idx)]
            else:
                cols=['IPERM','Sorted X' if abs(flag)==2 else 'Original X']
                rows=[[j+1,x[j if abs(flag)==2 else i]] for i,j in enumerate(idx)]
        return api.result({'Rows':n},cols,rows)

    for name in NAMES:
        op=name[1:]
        if name[0]=='H':
            data=api.field('data','Labels, one per line','Zinc\nAluminium\nCopper','labels')
        elif op=='SORT':
            data=api.T('data','Keys and companion values',[[3,30],[1,10],[2,20]],['X','Y'])
        else:
            data=api.T('data','Values',[[3],[1],[2]],['X'])
        if op=='PPERM':
            extra=api.T('perm','Source rows',[[2],[3],[1]],['IPERM'])
            tip='Use each row number once, starting at 1.'
            title='Apply permutation'
        else:
            extra=api.F('flag','Order flag (+ ascending, - descending)',2)
            tip='Use 1 or -1 to keep '+('Y' if op=='SORT' else 'X')+' unchanged, 2 or -2 to reorder it. Ties retain input order.'
            title='Sort paired columns' if op=='SORT' else 'Find permutation'
        api.register(name.lower(),'N - Sorting and permutations',name+' - '+title,
                     {'S':'Single','D':'Double','I':'Integer','H':'Text'}[name[0]],tip,
                     [data,extra],lambda p,key=name:run(key,p))
