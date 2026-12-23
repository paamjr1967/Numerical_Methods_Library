from .._rt import _fmod, _imod, _sign, sin

RADDEG = 0.017453292519943295

def dsindg(_X):
    """Compute the sine of an argument in degrees."""
    DSINDG = 0.0
    X = _X[0][_X[1]]
    N = 0
    DSINDG = sin(RADDEG*X)
    if _fmod(X, 90.0) != 0.0:
        return DSINDG
    N = int(abs(X)/90.0 + 0.5)
    N = _imod(N, 2)
    if N == 0:
        DSINDG = 0.0
    if N == 1:
        DSINDG = _sign(1.0, DSINDG)
    return DSINDG
