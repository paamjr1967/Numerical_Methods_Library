from .._rt import _io, _pad
from .d1mach import d1mach
from .xermsg import xermsg

def dchkw(_NAME, _LOCIW, _LENIW, _LOCW, _LENW, _IERR, _ITER, _ERR):
    """SLAP WORK/IWORK Array Bounds Checker. This routine checks the work array lengths and interfaces to the SLATEC error handler if a problem is found."""
    NAME = _NAME[0][_NAME[1]]
    LOCIW = _LOCIW[0][_LOCIW[1]]
    LENIW = _LENIW[0][_LENIW[1]]
    LOCW = _LOCW[0][_LOCW[1]]
    LENW = _LENW[0][_LENW[1]]
    IERR_, oIERR = _IERR
    ITER_, oITER = _ITER
    ERR_, oERR = _ERR
    XERN1 = XERN2 = XERNAM = '        '
    IERR_[oIERR] = 0
    ITER_[oITER] = 0
    ERR_[oERR] = d1mach(([1], 0))
    if LOCIW > LENIW:
        IERR_[oIERR] = 1
        ERR_[oERR] = d1mach(([2], 0))
        XERNAM = _pad(NAME, 8)
        XERN1 = _pad(_io.sformat('(I8)', [LOCIW]), 8)
        XERN2 = _pad(_io.sformat('(I8)', [LENIW]), 8)
        xermsg((['SLATEC'], 0), (['DCHKW'], 0), (['In ' + XERNAM + ', INTEGER work array too short.  ' + 'IWORK needs ' + XERN1 + '; have allocated ' + XERN2], 0), ([1], 0), ([1], 0))
    if LOCW > LENW:
        IERR_[oIERR] = 1
        ERR_[oERR] = d1mach(([2], 0))
        XERNAM = _pad(NAME, 8)
        XERN1 = _pad(_io.sformat('(I8)', [LOCW]), 8)
        XERN2 = _pad(_io.sformat('(I8)', [LENW]), 8)
        xermsg((['SLATEC'], 0), (['DCHKW'], 0), (['In ' + XERNAM + ', DOUBLE PRECISION work array too ' + 'short.  RWORK needs ' + XERN1 + '; have allocated ' + XERN2], 0), ([1], 0), ([1], 0))
    return
