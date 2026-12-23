from .rfftb1 import rfftb1

def rfftb(_N, _R, _WSAVE):
    """Compute the backward fast Fourier transform of a real coefficient array."""
    N = _N[0][_N[1]]
    R_, oR_ = _R
    oR = oR_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N == 1:
        return
    rfftb1(_N, _R, _WSAVE, (WSAVE_, oWSAVE+N+1), (WSAVE_, oWSAVE+2*N+1))
    return
