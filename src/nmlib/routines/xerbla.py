from .._rt import _io, _pad
from .xermsg import xermsg

def xerbla(_SRNAME, _INFO):
    """Error handler for the Level 2 and Level 3 BLAS Routines."""
    SRNAME = _SRNAME[0][_SRNAME[1]]
    INFO = _INFO[0][_INFO[1]]
    XERN1 = '  '
    XERN1 = _pad(_io.sformat('(I2)', [INFO]), 2)
    xermsg((['SLATEC'], 0), _SRNAME, (['On entry to ' + SRNAME + ' parameter number ' + XERN1 + ' had an illegal value'], 0), _INFO, ([1], 0))
    return
