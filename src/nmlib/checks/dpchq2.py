from .._rt import _io
from ..routines.d1mach import d1mach
from ..routines.dpchia import dpchia

N = 7
NPAIRS = 17
ONE = 1.0
THREE = 3.0
THRQTR = 0.75
TWO = 2.0
IEREXP = [0, 0, 0, 0, 2, 0, 0, 2, 1, 3, 3, 3, 0, 0, 0, 0, 0]
A = [-3.0, 3.0, -0.5, -0.5, -0.5, -4.0, -4.0, 3.0, -5.0, -5.0, -6.0, 6.0, -1.5, -1.5, -3.0, 3.0, 0.5]
B = [3.0, -3.0, 1.0, 2.0, 5.0, -0.5, 4.0, 5.0, -3.0, 5.0, -5.0, 5.0, -0.5, -1.0, -2.5, 3.5, 0.5]
X = [-4.0, -2.0, -0.9, 0.0, 0.9, 2.0, 4.0]

def dpchq2(_LUN, _KPRINT, _IPASS):
    """Test the PCHIP integrators DPCHIA and DPCHID."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    SKIP_ = [False]
    I = IFAIL = 0
    CALC = ERRMAX = ERROR = MACHEP = TOL = TRUE = AX = 0.0
    FAIL = False
    D = [0.0]*307
    F = [0.0]*307
    def FCN(AX_f): return THREE*AX_f*AX_f*(AX_f - TWO)
    def DERIV(AX_f): return THREE*AX_f*(TWO*(AX_f - TWO) + AX_f)
    def ANTDER(AX_f): return AX_f**3*(THRQTR*AX_f - TWO)
    MACHEP = d1mach(([4], 0))
    TOL = 100.0*MACHEP
    for I in range(1, N + 1):
        F[I-1] = FCN(X[I-1])
        D[I-1] = DERIV(X[I-1])
    if KPRINT >= 3:
        _io.write(LUN, "'1'//10X,'TEST DPCHIP INTEGRATORS'", [])
    if KPRINT >= 2:
        _io.write(LUN, "//10X,'DPCHQ2 RESULTS'/10X,'--------------'", [])
    if KPRINT >= 3:
        _io.write(LUN, "// 5X,'DATA:' //11X,'X',9X,'F',9X,'D' /(5X,3F10.3)", [*[_x for I_i in range(1, N + 1) for _x in [X[I_i-1], F[I_i-1], D[I_i-1]]]])
    if KPRINT >= 3:
        _io.write(LUN, "// 5X,'TEST RESULTS:'                                             //'    A     B    ERR     TRUE',16X,'CALC',15X,'ERROR'", [])
    IFAIL = 0
    SKIP_[0] = False
    for I in range(1, NPAIRS + 1):
        CALC = dpchia(([N], 0), (X, 0), (F, 0), (D, 0), ([1], 0), (SKIP_, 0), (A, I-1), (B, I-1), (IERR_, 0))
        if IERR_[0] >= 0:
            FAIL = IERR_[0] != IEREXP[I-1]
            TRUE = ANTDER(B[I-1]) - ANTDER(A[I-1])
            ERROR = CALC - TRUE
            if KPRINT >= 3:
                if FAIL:
                    _io.write(LUN, "2F6.1,I5,1P,2D20.10,D15.5,'  (',I1,') *****'", [A[I-1], B[I-1], IERR_[0], TRUE, CALC, ERROR, IEREXP[I-1]])
                else:
                    _io.write(LUN, '2F6.1,I5,1P,2D20.10,D15.5', [A[I-1], B[I-1], IERR_[0], TRUE, CALC, ERROR])
            ERROR = abs(ERROR)/max(ONE, abs(TRUE))
            if FAIL or ERROR > TOL:
                IFAIL = IFAIL + 1
            if I == 1:
                ERRMAX = ERROR
            else:
                ERRMAX = max(ERRMAX, ERROR)
        else:
            if KPRINT >= 3:
                _io.write(LUN, '2F6.1,I5,1P,2D20.10,D15.5', [A[I-1], B[I-1], IERR_[0]])
            IFAIL = IFAIL + 1
    if KPRINT >= 2:
        _io.write(LUN, "/'  MAXIMUM RELATIVE ERROR IS:',1P,D15.5,                                        ',   TOLERANCE:',1P,D15.5", [ERRMAX, TOL])
        if IFAIL != 0:
            _io.write(LUN, "/' *** TROUBLE ***',I5,' INTEGRATION TESTS FAILED.'", [IFAIL])
    if IFAIL == 0:
        IPASS_[oIPASS] = 1
        if KPRINT >= 2:
            _io.write(LUN, "/' ------------ DPCHIP PASSED  ALL INTEGRATION TESTS',            ' ------------'", [])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 1:
            _io.write(LUN, "/' ************ DPCHIP FAILED SOME INTEGRATION TESTS',            ' ************'", [])
    return
