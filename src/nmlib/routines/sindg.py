from .._rt import _fmod, _imod, _sign, sin

RADDEG = 0.017453292519943295

def sindg(_X):
    """Compute the sine of an argument in degrees."""
    SINDG = 0.0
    X = _X[0][_X[1]]
    N = 0
    SINDG = sin(RADDEG*X)
    if _fmod(X, 90.0) != 0.0:
        return SINDG
    N = int(abs(X)/90.0 + 0.5)
    N = _imod(N, 2)
    if N == 0:
        SINDG = 0.0
    if N == 1:
        SINDG = _sign(1.0, SINDG)
    return SINDG
