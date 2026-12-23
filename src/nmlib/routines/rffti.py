from .rffti1 import rffti1

def rffti(_N, _WSAVE):
    """Initialize a work array for RFFTF and RFFTB."""
    N = _N[0][_N[1]]
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N == 1:
        return
    rffti1(_N, (WSAVE_, oWSAVE+N+1), (WSAVE_, oWSAVE+2*N+1))
    return
