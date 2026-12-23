from .._rt import _common, _io
from .check0 import check0
from .check1 import check1
from .check2 import check2
from .header import header

C_COMBLA = _common('COMBLA', 7)
DFAC = 0.0625
DQFAC = 0.0625
SFAC = 0.0625
SDFAC = 0.5
JTEST = [1]*38

def blachk(_LUN, _KPRINT, _IPASS):
    """Quick check for Basic Linear Algebra Subprograms."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    C_COMBLA[0] = LUN
    IPASS_[oIPASS] = 1
    if KPRINT >= 2:
        _io.write(C_COMBLA[0], '1H1,50HQUICK CHECK OF 38 BASIC LINEAR ALGEBRA SUBROUTINES/', [])
    _r1 = range(1, 39)
    for C_COMBLA[1] in _r1:
        if JTEST[C_COMBLA[1]-1] != 0:
            _p2 = 0
            while True:
                if _p2 == 0:
                    header(_KPRINT)
                    C_COMBLA[6] = True
                    C_COMBLA[3] = 9999
                    C_COMBLA[4] = 9999
                    C_COMBLA[5] = 9999
                    _t3 = C_COMBLA[1]
                    if _t3 == 1:
                        _p2 = 12
                        continue
                    if _t3 == 2:
                        _p2 = 12
                        continue
                    if _t3 == 3:
                        _p2 = 12
                        continue
                    if _t3 == 4:
                        _p2 = 12
                        continue
                    if _t3 == 5:
                        _p2 = 12
                        continue
                    if _t3 == 6:
                        _p2 = 12
                        continue
                    if _t3 == 7:
                        _p2 = 12
                        continue
                    if _t3 == 8:
                        _p2 = 12
                        continue
                    if _t3 == 9:
                        _p2 = 12
                        continue
                    if _t3 == 10:
                        _p2 = 12
                        continue
                    if _t3 == 11:
                        _p2 = 12
                        continue
                    if _t3 == 12:
                        _p2 = 10
                        continue
                    if _t3 == 13:
                        _p2 = 10
                        continue
                    if _t3 == 14:
                        _p2 = 12
                        continue
                    if _t3 == 15:
                        _p2 = 12
                        continue
                    if _t3 == 16:
                        _p2 = 10
                        continue
                    if _t3 == 17:
                        _p2 = 10
                        continue
                    if _t3 == 18:
                        _p2 = 12
                        continue
                    if _t3 == 19:
                        _p2 = 12
                        continue
                    if _t3 == 20:
                        _p2 = 12
                        continue
                    if _t3 == 21:
                        _p2 = 12
                        continue
                    if _t3 == 22:
                        _p2 = 12
                        continue
                    if _t3 == 23:
                        _p2 = 12
                        continue
                    if _t3 == 24:
                        _p2 = 12
                        continue
                    if _t3 == 25:
                        _p2 = 12
                        continue
                    if _t3 == 26:
                        _p2 = 11
                        continue
                    if _t3 == 27:
                        _p2 = 11
                        continue
                    if _t3 == 28:
                        _p2 = 11
                        continue
                    if _t3 == 29:
                        _p2 = 11
                        continue
                    if _t3 == 30:
                        _p2 = 11
                        continue
                    if _t3 == 31:
                        _p2 = 11
                        continue
                    if _t3 == 32:
                        _p2 = 11
                        continue
                    if _t3 == 33:
                        _p2 = 11
                        continue
                    if _t3 == 34:
                        _p2 = 11
                        continue
                    if _t3 == 35:
                        _p2 = 11
                        continue
                    if _t3 == 36:
                        _p2 = 11
                        continue
                    if _t3 == 37:
                        _p2 = 11
                        continue
                    if _t3 == 38:
                        _p2 = 11
                        continue
                    _p2 = 10
                if _p2 == 10:
                    check0(([SFAC], 0), ([DFAC], 0), _KPRINT)
                    _p2 = 50
                    continue
                if _p2 == 11:
                    check1(([SFAC], 0), ([DFAC], 0), _KPRINT)
                    _p2 = 50
                    continue
                if _p2 == 12:
                    check2(([SFAC], 0), ([SDFAC], 0), ([DFAC], 0), ([DQFAC], 0), _KPRINT)
                    _p2 = 50
                if _p2 == 50:
                    if KPRINT >= 2 and C_COMBLA[6]:
                        _io.write(C_COMBLA[0], '1H+,39X,4HPASS', [])
                    if not C_COMBLA[6]:
                        IPASS_[oIPASS] = 0
                break
    else: C_COMBLA[1] = _r1.start + len(_r1)*_r1.step
    if KPRINT >= 2 and IPASS_[oIPASS] == 1:
        _io.write(C_COMBLA[0], '/54H ****************BLAS PASSED ALL TESTS****************', [])
    if KPRINT >= 1 and IPASS_[oIPASS] == 0:
        _io.write(C_COMBLA[0], '/54H ****************BLAS FAILED SOME TESTS***************', [])
    return
