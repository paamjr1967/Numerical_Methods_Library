from .._rt import _fmod, _imod, _sign, cos

RADDEG = 0.017453292519943295

def cosdg(_X):
    """Compute the cosine of an argument in degrees."""
    COSDG = 0.0
    X = _X[0][_X[1]]
    N = 0
    COSDG = cos(RADDEG*X)
    if _fmod(X, 90.0) != 0.0:
        return COSDG
    N = int(abs(X)/90.0 + 0.5)
    N = _imod(N, 2)
    if N == 0:
        COSDG = _sign(1.0, COSDG)
    if N == 1:
        COSDG = 0.0
    return COSDG
