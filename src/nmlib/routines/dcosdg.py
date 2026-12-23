from .._rt import _fmod, _imod, _sign, cos

RADDEG = 0.017453292519943295

def dcosdg(_X):
    """Compute the cosine of an argument in degrees."""
    DCOSDG = 0.0
    X = _X[0][_X[1]]
    N = 0
    DCOSDG = cos(RADDEG*X)
    if _fmod(X, 90.0) != 0.0:
        return DCOSDG
    N = int(abs(X)/90.0 + 0.5)
    N = _imod(N, 2)
    if N == 0:
        DCOSDG = _sign(1.0, DCOSDG)
    if N == 1:
        DCOSDG = 0.0
    return DCOSDG
