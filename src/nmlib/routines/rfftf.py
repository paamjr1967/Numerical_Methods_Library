from .rfftf1 import rfftf1

def rfftf(_N, _R, _WSAVE):
    """Compute the forward transform of a real, periodic sequence."""
    N = _N[0][_N[1]]
    R_, oR_ = _R
    oR = oR_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N == 1:
        return
    rfftf1(_N, _R, _WSAVE, (WSAVE_, oWSAVE+N+1), (WSAVE_, oWSAVE+2*N+1))
    return
