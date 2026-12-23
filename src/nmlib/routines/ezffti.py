from .ezfft1 import ezfft1

def ezffti(_N, _WSAVE):
    """Initialize a work array for EZFFTF and EZFFTB."""
    N = _N[0][_N[1]]
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N == 1:
        return
    ezfft1(_N, (WSAVE_, oWSAVE+2*N+1), (WSAVE_, oWSAVE+3*N+1))
    return
