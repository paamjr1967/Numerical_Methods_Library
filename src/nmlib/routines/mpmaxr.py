from .._rt import _common
from .mpchk import mpchk

C_MPCOM = _common('MPCOM', 35)

def mpmaxr(_X):
    """Subsidiary to DQDOTA and DQDOTI"""
    IT = I = 0
    X_, oX_ = _X
    oX = oX_ - 1
    mpchk(([1], 0), ([4], 0))
    IT = C_MPCOM[0] - 1
    for I in range(1, C_MPCOM[1] + 1):
        X_[oX+I+2] = IT
    X_[oX+1] = 1
    X_[oX+2] = C_MPCOM[2]
    return
