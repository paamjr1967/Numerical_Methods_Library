from .._rt import _io, _pad
from .j4save import j4save
from .xermsg import xermsg

def xsetua(_IUNITA, _N):
    """Set logical unit numbers (up to 5) to which error messages are to be sent."""
    N = _N[0][_N[1]]
    XERN1 = '        '
    I = INDEX = 0
    IUNITA_, oIUNITA_ = _IUNITA
    oIUNITA = oIUNITA_ - 1
    if N < 1 or N > 5:
        XERN1 = _pad(_io.sformat('(I8)', [N]), 8)
        xermsg((['SLATEC'], 0), (['XSETUA'], 0), (['INVALID NUMBER OF UNITS, N = ' + XERN1], 0), ([1], 0), ([2], 0))
        return
    for I in range(1, N + 1):
        INDEX = I + 4
        if I == 1:
            INDEX = 3
        JUNK = j4save(([INDEX], 0), (IUNITA_, oIUNITA+I), ([True], 0))
    JUNK = j4save(([5], 0), _N, ([True], 0))
    return
