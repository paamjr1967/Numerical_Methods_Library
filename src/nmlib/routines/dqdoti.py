from .._rt import _common
from .mpadd import mpadd
from .mpblas import mpblas
from .mpcdm import mpcdm
from .mpcmd import mpcmd
from .mpmul import mpmul

C_MPCOM = _common('MPCOM', 35)
I1_ = [0]

def dqdoti(_N, _DB, _QC, _DX, _INCX, _DY, _INCY):
    """Compute the inner product of two vectors with extended precision accumulation and result."""
    DQDOTI_ = [0.0]
    N = _N[0][_N[1]]
    DB = _DB[0][_DB[1]]
    INCX = _INCX[0][_INCX[1]]
    INCY = _INCY[0][_INCY[1]]
    IX = IY = 0
    QC_, oQC_ = _QC
    oQC = oQC_ - 1
    DX_, oDX_ = _DX
    oDX = oDX_ - 1
    DY_, oDY_ = _DY
    oDY = oDY_ - 1
    QX = [0]*30
    QY = [0]*30
    if I1_[0] == 0:
        mpblas((I1_, 0))
    QC_[oQC+1] = 0
    if DB != 0.0:
        mpcdm(_DB, (QX, 0))
        mpadd(_QC, (QX, 0), _QC)
    if N == 0:
        mpcmd(_QC, (DQDOTI_, 0))
        return DQDOTI_[0]
    IX = 1
    IY = 1
    if INCX < 0:
        IX = (-N + 1)*INCX + 1
    if INCY < 0:
        IY = (-N + 1)*INCY + 1
    for I in range(1, N + 1):
        mpcdm((DX_, oDX+IX), (QX, 0))
        mpcdm((DY_, oDY+IY), (QY, 0))
        mpmul((QX, 0), (QY, 0), (QX, 0))
        mpadd(_QC, (QX, 0), _QC)
        IX = IX + INCX
        IY = IY + INCY
    mpcmd(_QC, (DQDOTI_, 0))
    return DQDOTI_[0]
