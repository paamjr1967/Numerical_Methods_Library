"""FFTPACK conventions. Mixed radix transforms with natural-order output."""
import numpy as np

OPS=dict(CFFTF='Complex forward FFT',CFFTB='Complex backward FFT',RFFTF='Real FFT to packed spectrum',
 RFFTB='Packed spectrum to real samples',EZFFTF='Fourier series coefficients',EZFFTB='Fourier series synthesis',
 COST='Cosine transform I',SINT='Sine transform I',COSQF='Quarter-wave cosine forward',
 COSQB='Quarter-wave cosine backward',SINQF='Quarter-wave sine forward',SINQB='Quarter-wave sine backward')
NAMES=list(OPS)

def fft(x,sign=-1):
    """Cooley-Tukey decomposition. No normalization in either direction."""
    n=len(x)
    if n==1: return x.astype(complex)
    radix=next((i for i in (4,2,3,5,*range(7,int(np.sqrt(n))+1,2)) if n%i==0),n)
    w=np.exp((sign*2j*np.pi/n)*np.arange(n))
    if radix==n:
        # Avoid an n by n workspace for a large prime.
        k=np.arange(n)
        return np.array([w[(j*k)%n]@x for j in range(n)])
    z=np.zeros(n,complex)
    for j in range(radix):
        part=fft(x[j::radix],sign)
        z+=np.tile(part,radix)*w[(j*np.arange(n))%n]
    return z

def real_transform(op,x):
    n=len(x)
    if op=='RFFTF':
        z=fft(x)
        r=np.empty(n)
        r[0]=z[0].real
        r[1::2]=z[1:n//2+1].real
        r[2::2]=z[1:(n+1)//2].imag
        return r
    if op=='RFFTB':
        z=np.zeros(n,complex)
        z[0]=x[0]
        z[1:n//2+1]=x[1::2]
        z[1:(n+1)//2]+=1j*x[2::2]
        z[n//2+1:]=z[1:(n+1)//2][::-1].conj()
        return fft(z,1).real
    if op=='COST':
        if n<2: raise ValueError('COST needs at least two samples.')
        return fft(np.r_[x,x[-2:0:-1]]).real[:n]
    if op=='SINT': return -fft(np.r_[0,x,0,-x[::-1]]).imag[1:n+1]
    signs=(-1.)**np.arange(n)
    if op=='SINQF': return signs*real_transform('COSQF',x[::-1])
    if op=='SINQB': return real_transform('COSQB',x*signs)[::-1]
    phase=np.exp(1j*np.pi*np.arange(n)/(2*n))
    if op=='COSQB': return 2*(fft(np.r_[x,x[::-1]])[:n]*phase.conj()).real
    z=np.zeros(2*n,complex)
    z[:n]=x*phase
    z[n+1:]=z[1:n][::-1].conj()
    return fft(z,1)[:n].real

def analysis(x):
    n=len(x)
    z=fft(x)[:n//2+1]*(2/n)
    z[0]=z[0].real/2
    if n%2==0: z[-1]=z[-1].real/2
    return np.column_stack((z.real,-z.imag))

def synthesis(ab,n):
    if ab.shape!=(n//2+1,2): raise ValueError('Supply floor(n/2)+1 rows of cosine and sine coefficients.')
    if ab[0,1]!=0 or (n%2==0 and ab[-1,1]!=0): raise ValueError('Zero-frequency and Nyquist sine coefficients must be zero.')
    z=np.zeros(n,complex)
    z[:len(ab)]=(ab[:,0]-1j*ab[:,1])/2
    z[0]*=2
    if n%2==0: z[n//2]*=2
    z[len(ab):]=z[1:(n+1)//2][::-1].conj()
    return fft(z,1).real

def register(api):
    for op,title in OPS.items():
        fields=[api.T('data','Samples in order',[[0],[1],[0],[-1]],['Value'])]
        if op.startswith('CFFT'): fields=[api.T('data','Complex samples',[[1,0],[0,1],[-1,0],[0,-1]],['Real','Imaginary'])]
        if op=='EZFFTB': fields=[api.F('n','Output length',4),api.T('data','Coefficients starting at frequency zero',[[0,0],[0,1],[0,0]],['Cosine','Sine'])]
        if op=='RFFTB': fields=[api.T('data','Packed spectrum',[[0],[0],[-2],[0]],['Value'])]
        def handle(p,op=op):
            a=api.matrix(p['data'],2048,2)
            n=len(a)
            if a.shape[1]!=(2 if op.startswith('CFFT') or op=='EZFFTB' else 1): raise ValueError('Check column count.')
            labels=['Value']
            factor=n
            if op.startswith('CFFT'):
                z=fft(a[:,0]+1j*a[:,1],1 if op=='CFFTB' else -1)
                values=np.column_stack([z.real,z.imag])
                labels=['Real','Imaginary']
            elif op=='EZFFTF':
                values=analysis(a[:,0])
                labels=['Cosine','Sine']
                factor=1
            elif op=='EZFFTB':
                n=api.integer(p['n'],1,2048)
                values=synthesis(a,n)[:,None]
                factor=1
            else:
                values=real_transform(op,a[:,0])[:,None]
                if op=='COST': factor=2*(n-1)
                if op=='SINT': factor=2*(n+1)
                if 'Q' in op: factor=4*n
            y=np.hypot(*values.T) if len(labels)==2 else values[:,0]
            plot=api.line(range(len(y)),y,'Index','Magnitude' if len(labels)==2 else 'Value') if len(y)>1 else None
            return api.result({'Signal length':n,'Round-trip multiplier':factor},labels,values.tolist(),plot)
        api.register(op.lower(),'J · Fourier and trigonometric transforms',op+' · '+title,'FFTPACK · double arithmetic',
          'Rows start at index zero. Prepare inverse normalizes automatically. For manual round trips divide the final result by the displayed multiplier.',fields,handle)
