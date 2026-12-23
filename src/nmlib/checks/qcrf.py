from .._rt import _io
from ..routines.numxer import numxer
from ..routines.r1mach import r1mach
from ..routines.rf import rf
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

def qcrf(_LUN, _KPRINT, _IPASS):
    """Quick check for RF."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    CONTRL_ = [0]
    IER_ = [0]
    KONTRL = IPASS1 = IPASS2 = IPASS3 = IPASS4 = 0
    ALEM = TRF = DIF = 0.0
    xerclr()
    xgetf((CONTRL_, 0))
    if KPRINT >= 3:
        KONTRL = 1
    else:
        KONTRL = 0
    xsetf(([KONTRL], 0))
    if KPRINT >= 3:
        _io.write(LUN, "' RF - FORCE ERROR 1 TO OCCUR'", [])
    TRF = rf(([-1.0], 0), ([-1.0], 0), ([-1.0], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 1:
        IPASS1 = 1
    else:
        IPASS1 = 0
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "' RF - FORCE ERROR 2 TO OCCUR'", [])
    TRF = rf(([r1mach(([1], 0))], 0), ([r1mach(([1], 0))], 0), ([r1mach(([1], 0))], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 2:
        IPASS2 = 1
    else:
        IPASS2 = 0
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "' RF - FORCE ERROR 3 TO OCCUR'", [])
    TRF = rf(([r1mach(([2], 0))], 0), ([r1mach(([2], 0))], 0), ([r1mach(([2], 0))], 0), (IER_, 0))
    IER_[0] = numxer((IER_, 0))
    if IER_[0] == 3:
        IPASS3 = 1
    else:
        IPASS3 = 0
    xerclr()
    ALEM = 1.3110287771460598
    TRF = rf(([0.0], 0), ([1.0], 0), ([2.0], 0), (IER_, 0))
    xerclr()
    DIF = TRF - ALEM
    if abs(DIF/ALEM) < 1000.0*r1mach(([4], 0)) and IER_[0] == 0:
        IPASS4 = 1
    else:
        IPASS4 = 0
    IPASS_[oIPASS] = min(IPASS1, IPASS2, IPASS3, IPASS4)
    if KPRINT == 0:
        xsetf((CONTRL_, 0))
        return
    elif KPRINT == 1:
        if IPASS_[oIPASS] == 1:
            xsetf((CONTRL_, 0))
            return
        else:
            _io.write(LUN, "' RF - FAILED'", [])
            xsetf((CONTRL_, 0))
            return
    else:
        if IPASS_[oIPASS] == 1:
            _io.write(LUN, "' RF - PASSED'", [])
            xsetf((CONTRL_, 0))
            return
        else:
            _io.write(LUN, "' RF - FAILED'", [])
            if IPASS4 == 0:
                _io.write(LUN, "' CORRECT ANSWER =', 1PE14.6 /                                    'COMPUTED ANSWER =',   E14.6 /                                    '     DIFFERENCE =',   E14.6", [ALEM, TRF, DIF])
            xsetf((CONTRL_, 0))
            return
    xsetf((CONTRL_, 0))
    return
