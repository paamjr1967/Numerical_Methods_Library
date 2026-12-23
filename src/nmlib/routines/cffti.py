from .cffti1 import cffti1

def cffti(_N, _WSAVE):
    """Initialize a work array for CFFTF and CFFTB."""
    N = _N[0][_N[1]]
    IW1 = IW2 = 0
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N == 1:
        return
    IW1 = N + N + 1
    IW2 = IW1 + N + N
    cffti1(_N, (WSAVE_, oWSAVE+IW1), (WSAVE_, oWSAVE+IW2))
    return
