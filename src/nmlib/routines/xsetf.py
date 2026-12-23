from .._rt import _io, _pad
from .j4save import j4save
from .xermsg import xermsg

def xsetf(_KONTRL):
    """Set the error control flag."""
    KONTRL = _KONTRL[0][_KONTRL[1]]
    XERN1 = '        '
    if abs(KONTRL) > 2:
        XERN1 = _pad(_io.sformat('(I8)', [KONTRL]), 8)
        xermsg((['SLATEC'], 0), (['XSETF'], 0), (['INVALID ARGUMENT = ' + XERN1], 0), ([1], 0), ([2], 0))
        return
    JUNK = j4save(([2], 0), _KONTRL, ([True], 0))
    return
