from .._rt import _io
from ..routines.d1mach import d1mach
from ..routines.drc import drc
from ..routines.numxer import numxer
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def qcdrc(_LUN, _KPRINT, _IPASS):
    """Quick check for DRC."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    CONTRL_ = [0]
    IER_ = [0]
    KONTRL = IPASS1 = IPASS2 = IPASS3 = IPASS4 = 0
    PI = TRC = DIF = 0.0
    xerclr()
    xgetf((CONTRL_, 0))
    if KPRINT >= 3:
        KONTRL = 1
    else:
        KONTRL = 0
    xsetf(([KONTRL], 0))
    if KPRINT >= 3:
        _io.write(LUN, "' DRC - FORCE ERROR 1 TO OCCUR'", [])
    TRC = drc(([-1.0], 0), ([-1.0], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 1:
        IPASS1 = 1
    else:
        IPASS1 = 0
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "' DRC - FORCE ERROR 2 TO OCCUR'", [])
    TRC = drc(([d1mach(([1], 0))], 0), ([d1mach(([1], 0))], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 2:
        IPASS2 = 1
    else:
        IPASS2 = 0
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "' DRC - FORCE ERROR 3 TO OCCUR'", [])
    TRC = drc(([d1mach(([2], 0))], 0), ([d1mach(([2], 0))], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 3:
        IPASS3 = 1
    else:
        IPASS3 = 0
    xerclr()
    PI = 3.141592653589793
    TRC = drc(([0.0], 0), ([0.25], 0), (IER_, 0))
    xerclr()
    DIF = TRC - PI
    if abs(DIF/PI) < 1000.0*d1mach(([4], 0)) and IER_[0] == 0:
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
            _io.write(LUN, "' DRC - FAILED'", [])
            xsetf((CONTRL_, 0))
            return
    else:
        if IPASS_[oIPASS] == 1:
            _io.write(LUN, "' DRC - PASSED'", [])
            xsetf((CONTRL_, 0))
            return
        else:
            _io.write(LUN, "' DRC - FAILED'", [])
            if IPASS4 == 0:
                _io.write(LUN, "' CORRECT ANSWER =', 1PD20.14 /                                   'COMPUTED ANSWER =',   D20.14 /                                   '     DIFFERENCE =',   D20.14", [PI, TRC, DIF])
            xsetf((CONTRL_, 0))
            return
    xsetf((CONTRL_, 0))
    return
