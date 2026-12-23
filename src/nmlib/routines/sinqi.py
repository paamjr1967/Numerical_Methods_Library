from .cosqi import cosqi

def sinqi(_N, _WSAVE):
    """Initialize a work array for SINQF and SINQB."""
    N = _N[0][_N[1]]
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    cosqi(_N, _WSAVE)
    return
