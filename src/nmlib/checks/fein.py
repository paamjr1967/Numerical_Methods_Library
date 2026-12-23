from .._rt import _common, exp, log

C_FEINX = _common('FEINX', 3)

def fein(_T):
    """Subsidiary to EG8CK."""
    FEIN = 0.0
    T = _T[0][_T[1]]
    ALN = 0.0
    ALN = (C_FEINX[2] - T)*C_FEINX[0] - C_FEINX[1]*log(T)
    FEIN = exp(ALN)
    return FEIN
