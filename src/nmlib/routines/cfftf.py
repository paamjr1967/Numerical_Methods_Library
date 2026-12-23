from .._rt import _rview
from .cfftf1 import cfftf1

def cfftf(_N, _C, _WSAVE):
    """Compute the forward transform of a complex, periodic sequence."""
    N = _N[0][_N[1]]
    IW1 = IW2 = 0
    C_, oC_ = _C
    oC = oC_ - 1
    WSAVE_, oWSAVE_ = _WSAVE
    oWSAVE = oWSAVE_ - 1
    if N == 1:
        return
    IW1 = N + N + 1
    IW2 = IW1 + N + N
    cfftf1(_N, _rview(C_, oC_), _WSAVE, (WSAVE_, oWSAVE+IW1), (WSAVE_, oWSAVE+IW2))
    return
