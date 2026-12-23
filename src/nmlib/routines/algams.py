from .._rt import _aint, _fmod
from .alngam import alngam

def algams(_X, _ALGAM, _SGNGAM):
    """Compute the logarithm of the absolute value of the Gamma function."""
    X = _X[0][_X[1]]
    ALGAM_, oALGAM = _ALGAM
    SGNGAM_, oSGNGAM = _SGNGAM
    INT = 0
    ALGAM_[oALGAM] = alngam(_X)
    SGNGAM_[oSGNGAM] = 1.0
    if X > 0.0:
        return
    INT = int(_fmod(-_aint(X), 2.0) + 0.1)
    if INT == 0:
        SGNGAM_[oSGNGAM] = -1.0
    return
