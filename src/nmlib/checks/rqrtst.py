from .._rt import _io, sqrt
from ..routines.numxer import numxer
from .pass_ import pass_
from ..routines.r1mach import r1mach
from ..routines.rpqr79 import rpqr79
from ..routines.xerclr import xerclr
from ..routines.xgetf import xgetf
from ..routines.xsetf import xsetf

CHK = [complex(1.4142135623731, 1.4142135623731), complex(1.4142135623731, -1.4142135623731), 
    complex(0.0, 2.0), complex(0.0, -2.0), complex(-2.0, 0.0), complex(-1.4142135623731, 1.4142135623731), 
    complex(-1.4142135623731, -1.4142135623731)]

def rqrtst(_LUN, _KPRINT, _IPASS):
    """Quick check for RPQR79."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    KONTRL_ = [0]
    NERR_ = [0]
    FATAL = False
    TOL = BETA = 0.0
    J = I = 0
    ITMP = [0]*307
    ROOT = [complex(0.0, 0.0)]*307
    WORK = [0.0]*363
    COEF = [0.0]*308
    _j = 0
    if KPRINT >= 2:
        _io.write(LUN, "'1', /,' RPQR79 QUICK CHECK'", [])
    TOL = sqrt(r1mach(([4], 0)))
    IPASS_[oIPASS] = 1
    BETA = 0.0078125
    for J in range(1, 9):
        COEF[J-1] = BETA
        BETA = 2.0*BETA
    rpqr79(([7], 0), (COEF, 0), (ROOT, 0), (IERR_, 0), (WORK, 0))
    for I in range(1, 8):
        ITMP[I-1] = 0
    for I in range(1, 8):
        for J in range(1, 8):
            if abs(ROOT[I-1] - CHK[J-1]) <= TOL:
                ITMP[J-1] = 1
                _j = 40
                break
        if _j:
            _j = 0; continue
    IPASS_[oIPASS] = 1
    for I in range(1, 8):
        IPASS_[oIPASS] = IPASS_[oIPASS]*ITMP[I-1]
    if KPRINT >= 3 or KPRINT >= 2 and IPASS_[oIPASS] == 0:
        _io.write(LUN, "/, ' CHECK REAL AND IMAGINARY PARTS OF ROOT' /                      ' COEFFICIENTS'", [])
        _io.write(LUN, '/ (I6, 3X, 1P, E22.14)', [*[_x for J_i in range(1, 8 + 1) for _x in [J_i, COEF[J_i-1]]]])
        _io.write(LUN, "// 25X, 'TABLE of ROOTS' //                                       '   ROOT         REAL  PART', 12X, 'IMAG  PART' /                 '  NUMBER', 8X, 2(' of  ZERO ', 12X)", [])
        _io.write(LUN, 'I6, 3X, 1P, 2E22.14', [*[_x for J_i in range(1, 7 + 1) for _x in [J_i, ROOT[J_i-1]]]])
    if KPRINT >= 2:
        pass_(_LUN, ([1], 0), _IPASS)
    xgetf((KONTRL_, 0))
    if KPRINT <= 2:
        xsetf(([0], 0))
    else:
        xsetf(([1], 0))
    FATAL = False
    xerclr()
    if KPRINT >= 3:
        _io.write(LUN, "// ' TRIGGER 2 ERROR CONDITIONS' //", [])
    rpqr79(([0], 0), (COEF, 0), (ROOT, 0), (IERR_, 0), (WORK, 0))
    if numxer((NERR_, 0)) != 3:
        FATAL = True
    xerclr()
    COEF[0] = 0.0
    rpqr79(([2], 0), (COEF, 0), (ROOT, 0), (IERR_, 0), (WORK, 0))
    if numxer((NERR_, 0)) != 2:
        FATAL = True
    xerclr()
    xsetf((KONTRL_, 0))
    if FATAL:
        IPASS_[oIPASS] = 0
        if KPRINT >= 2:
            _io.write(LUN, "/ ' AT LEAST ONE INCORRECT ARGUMENT TEST FAILED'", [])
    else:
        if KPRINT >= 3:
            _io.write(LUN, "/ ' ALL INCORRECT ARGUMENT TESTS PASSED'", [])
    if IPASS_[oIPASS] == 1 and KPRINT > 1:
        _io.write(LUN, "/' **************RPQR79 PASSED ALL TESTS**************'", [])
    if IPASS_[oIPASS] == 0 and KPRINT != 0:
        _io.write(LUN, "/' **************RPQR79 FAILED SOME TESTS*************'", [])
    return
