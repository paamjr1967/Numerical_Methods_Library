from .._rt import _common, _io
from .mpchk import mpchk
from .mperr import mperr
from .mpmaxr import mpmaxr

C_MPCOM = _common('MPCOM', 35)

def mpovfl(_X):
    """Subsidiary to DQDOTA and DQDOTI"""
    X_, oX_ = _X
    oX = oX_ - 1
    mpchk(([1], 0), ([4], 0))
    mpmaxr(_X)
    _io.write(C_MPCOM[3], "' *** CALL TO MPOVFL, MP OVERFLOW OCCURRED ***'", [])
    mperr()
    return
