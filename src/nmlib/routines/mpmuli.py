from .mpmul2 import mpmul2

def mpmuli(_X, _IY, _Z):
    """Subsidiary to DQDOTA and DQDOTI"""
    IY = _IY[0][_IY[1]]
    X_, oX_ = _X
    oX = oX_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    mpmul2(_X, _IY, _Z, ([0], 0))
    return
