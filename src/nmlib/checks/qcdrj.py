from .._rt import _io
from ..routines.d1mach import d1mach
from ..routines.drj import drj
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def qcdrj(_LUN, _KPRINT, _IPASS):
    """Quick check for DRJ."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    CONTRL_ = [0]
    IER_ = [0]
    KONTRL = IPASS1 = IPASS2 = IPASS3 = IPASS4 = 0
    CONSJ = TRJ = DIF = 0.0
    xerclr()
    xgetf((CONTRL_, 0))
    if KPRINT >= 3:
        KONTRL = 1
    else:
        KONTRL = 0
    xsetf(([KONTRL], 0))
    if KPRINT >= 3:
        _io.write(LUN, "' DRJ - FORCE ERROR 1 TO OCCUR'", [])
    TRJ = drj(([-1.0], 0), ([-1.0], 0), ([-1.0], 0), ([-1.0], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 1:
        IPASS1 = 1
    else:
        IPASS1 = 0
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "' DRJ - FORCE ERROR 2 TO OCCUR'", [])
    TRJ = drj(([d1mach(([1], 0))], 0), ([d1mach(([1], 0))], 0), ([d1mach(([1], 0))], 0), ([d1mach(([1], 0))], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 2:
        IPASS2 = 1
    else:
        IPASS2 = 0
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "' DRJ - FORCE ERROR 3 TO OCCUR'", [])
    TRJ = drj(([d1mach(([2], 0))], 0), ([d1mach(([2], 0))], 0), ([d1mach(([2], 0))], 0), ([d1mach(([2], 0))], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 3:
        IPASS3 = 1
    else:
        IPASS3 = 0
    xerclr()
    CONSJ = 0.14297579667156754
    TRJ = drj(([2.0], 0), ([3.0], 0), ([4.0], 0), ([5.0], 0), (IER_, 0))
    xerclr()
    DIF = TRJ - CONSJ
    if abs(DIF/CONSJ) < 1000.0*d1mach(([4], 0)) and IER_[0] == 0:
        IPASS4 = 1
    else:
        IPASS4 = 0
    IPASS_[oIPASS] = min(IPASS1, IPASS2, IPASS3, IPASS4)
    if KPRINT <= 0:
        xsetf((CONTRL_, 0))
        return
    elif KPRINT == 1:
        if IPASS_[oIPASS] == 1:
            xsetf((CONTRL_, 0))
            return
        else:
            _io.write(LUN, "' DRJ - FAILED'", [])
            xsetf((CONTRL_, 0))
            return
    else:
        if IPASS_[oIPASS] == 1:
            _io.write(LUN, "' DRJ - PASSED'", [])
            xsetf((CONTRL_, 0))
            return
        else:
            _io.write(LUN, "' DRJ - FAILED'", [])
            if IPASS4 == 0:
                _io.write(LUN, "' CORRECT ANSWER =', 1PD20.14 /                                   'COMPUTED ANSWER =',   D20.14 /                                   '     DIFFERENCE =',   D20.14", [CONSJ, TRJ, DIF])
            xsetf((CONTRL_, 0))
            return
    xsetf((CONTRL_, 0))
    return
