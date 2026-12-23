from .._rt import log

CNUM = [1.0, -1.0, 1.0, -1.0, 1.0, -691.0, 1.0, -3617.0, 43867.0, -174611.0, 77683.0, -236364091.0]
CDENOM = [12.0, 120.0, 252.0, 240.0, 132.0, 32760.0, 12.0, 8160.0, 14364.0, 6600.0, 276.0, 65520.0]

def dxpsi(_A, _IPSIK, _IPSIX):
    """To compute values of the Psi function for DXLEGF."""
    DXPSI = 0.0
    A = _A[0][_A[1]]
    IPSIK = _IPSIK[0][_IPSIK[1]]
    IPSIX = _IPSIX[0][_IPSIX[1]]
    B = C = 0.0
    N = K1 = I = K = M = 0
    N = max(0, IPSIX - int(A))
    B = N + A
    K1 = IPSIK - 1
    C = 0.0
    for I in range(1, K1 + 1):
        K = IPSIK - I
        C = (C + CNUM[K-1]/CDENOM[K-1])/(B*B)
    DXPSI = log(B) - (C + 0.5/B)
    if N == 0:
        return DXPSI
    B = 0.0
    for M in range(1, N + 1):
        B = B + 1.0/(N - M + A)
    DXPSI = DXPSI - B
    return DXPSI
