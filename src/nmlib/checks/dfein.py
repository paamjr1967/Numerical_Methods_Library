from .._rt import _common, exp, log

C_DFEINX = _common('DFEINX', 3)

def dfein(_T):
    """Subsidiary to DEG8CK."""
    DFEIN = 0.0
    T = _T[0][_T[1]]
    ALN = 0.0
    ALN = (C_DFEINX[2] - T)*C_DFEINX[0] - C_DFEINX[1]*log(T)
    DFEIN = exp(ALN)
    return DFEIN
