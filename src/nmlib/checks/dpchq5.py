from .._rt import _io
from ..routines.d1mach import d1mach
from ..routines.dbvalu import dbvalu
from ..routines.dpchbs import dpchbs

D = [0.0, 0.38, 0.7173, 0.582, 0.0177, -0.5696, -0.5135, -0.0778, -0.0025]
F = [0.0079, 0.2369, 0.3679, 0.7788, 0.9999, 0.7788, 0.3679, 0.1083, 0.0079]
X = [-2.2, -1.2, -1.0, -0.5, -0.01, 0.5, 1.0, 2.0, 2.2]

def dpchq5(_LUN, _KPRINT, _IPASS):
    """Test the PCH to B-spline conversion routine DPCHBS."""
    LUN = _LUN[0][_LUN[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    IPASS_, oIPASS = _IPASS
    IERR_ = [0]
    INBV_ = [0]
    K_ = [0]
    NDIM_ = [0]
    NKNOTS_ = [0]
    I = IFAIL = J = KNOTYP = 0
    DCALC = DERR = DERMAX = FCALC = FERR = FERMAX = TERR = TERMAX = TOL = TOLZ = ANS = ERR = 0.0
    FAIL = False
    BCOEF = [0.0]*318
    T = [0.0]*322
    TSAVE = [0.0]*322
    WORK = [0.0]*444
    def RELERR(ERR_f, ANS_f): return abs(ERR_f)/max(1e-05, abs(ANS_f))
    IFAIL = 0
    TOL = 100*d1mach(([4], 0))
    TOLZ = 0.0
    if KPRINT >= 3:
        _io.write(LUN, "'1'//10X,'TEST PCH TO B-SPLINE CONVERTER'", [])
    if KPRINT >= 2:
        _io.write(LUN, "//10X,'DPCHQ5 RESULTS'/10X,'--------------'", [])
    if KPRINT >= 3:
        _io.write(LUN, "/4X,'(Results should be the same for all KNOTYP values.)'", [])
    for KNOTYP in range(2, -2, -1):
        dpchbs(([9], 0), (X, 0), (F, 0), (D, 0), ([1], 0), ([KNOTYP], 0), (NKNOTS_, 0), (T, 0), (BCOEF, 0), (NDIM_, 0), (K_, 0), (IERR_, 0))
        if KPRINT >= 3:
            _io.write(LUN, "/4X,'KNOTYP =',I2,':  NKNOTS =',I3,',  NDIM =',I3,                                ',  K =',I2,',  IERR =',I3", [KNOTYP, NKNOTS_[0], NDIM_[0], K_[0], IERR_[0]])
        if IERR_[0] != 0:
            IFAIL = IFAIL + 1
            if KPRINT >= 3:
                _io.write(LUN, "' *** Failed -- bad IERR value.'", [])
        else:
            INBV_[0] = 1
            FERMAX = 0.0
            DERMAX = 0.0
            if KPRINT >= 3:
                _io.write(LUN, "/15X,'X',9X,'KNOTS',10X,'F',7X,'FERR',8X,'D',7X,'DERR'", [])
                _io.write(LUN, '18X,2F8.2', [T[0], T[1]])
                J = 1
            for I in range(1, 10):
                FCALC = dbvalu((T, 0), (BCOEF, 0), (NDIM_, 0), (K_, 0), ([0], 0), (X, I-1), (INBV_, 0), (WORK, 0))
                FERR = F[I-1] - FCALC
                FERMAX = max(FERMAX, RELERR(FERR, F[I-1]))
                DCALC = dbvalu((T, 0), (BCOEF, 0), (NDIM_, 0), (K_, 0), ([1], 0), (X, I-1), (INBV_, 0), (WORK, 0))
                DERR = D[I-1] - DCALC
                DERMAX = max(DERMAX, RELERR(DERR, D[I-1]))
                if KPRINT >= 3:
                    J = J + 2
                    _io.write(LUN, '10X,3F8.2,F10.4,1P,D10.2,0P,F10.4,1P,D10.2', [X[I-1], T[J-1], T[J], F[I-1], FERR, D[I-1], DERR])
            if KPRINT >= 3:
                J = J + 2
                _io.write(LUN, '18X,2F8.2', [T[J-1], T[J]])
            FAIL = FERMAX > TOL or DERMAX > TOL
            if FAIL:
                IFAIL = IFAIL + 1
            if KPRINT >= 3 or KPRINT >= 2 and FAIL:
                _io.write(LUN, "/5X,'Maximum relative errors:'                                   /15X,'F-error =',1P,D13.5,5X,'D-error =',D13.5                     /5X,'Both should be less than  TOL =',D13.5", [FERMAX, DERMAX, TOL])
        if KNOTYP == 0:
            for I in range(1, NKNOTS_[0] + 1):
                TSAVE[I-1] = T[I-1]
        elif KNOTYP == -1:
            TERMAX = 0.0
            for I in range(1, NKNOTS_[0] + 1):
                TERR = abs(T[I-1] - TSAVE[I-1])
                TERMAX = max(TERMAX, TERR)
            if TERMAX > TOLZ:
                IFAIL = IFAIL + 1
                if KPRINT >= 2:
                    _io.write(LUN, "/' *** T-ARRAY MAXIMUM CHANGE =',1P,D13.5,                           ';  SHOULD NOT EXCEED TOLZ =',D13.5", [TERMAX, TOLZ])
    if KPRINT >= 2 and IFAIL != 0:
        _io.write(LUN, "/' *** TROUBLE ***',I5,' CONVERSION TESTS FAILED.'", [IFAIL])
    if IFAIL == 0:
        IPASS_[oIPASS] = 1
        if KPRINT >= 2:
            _io.write(LUN, "/' ------------ DPCHIP PASSED  ALL CONVERSION TESTS',             ' ------------'", [])
    else:
        IPASS_[oIPASS] = 0
        if KPRINT >= 1:
            _io.write(LUN, "/' ************ DPCHIP FAILED SOME CONVERSION TESTS',             ' ************'", [])
    return
