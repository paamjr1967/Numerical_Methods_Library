from .._rt import _io, sqrt
from ..routines.d1mach import d1mach
from ..routines.dchfdv import dchfdv
from ..routines.dchfev import dchfev
from .dfdtru import dfdtru
from ..routines.rand import rand

NINT = 3
FOUR = 4.0
ONE = 1.0
SMALL = 1e-10
TEN = 10.0
ZERO = 0.0
LEFT = [-1.5, 2e-10, 1.0]
RIGHT = [2.5, 3e-10, 100000000.0]

def devchk(_LOUT, _KPRINT, _NPTS, _XEV, _FEV, _DEV, _FEV2, _FAIL):
    """Test evaluation accuracy of DCHFDV and DCHFEV for DPCHQ1."""
    LOUT = _LOUT[0][_LOUT[1]]
    KPRINT = _KPRINT[0][_KPRINT[1]]
    NPTS = _NPTS[0][_NPTS[1]]
    FAIL_, oFAIL = _FAIL
    IERR_ = [0]
    D1_ = [0.0]
    D2_ = [0.0]
    DTRUE_ = [0.0]
    F1_ = [0.0]
    F2_ = [0.0]
    FTRUE_ = [0.0]
    I = IINT = 0
    AED = AED2 = AEDMAX = AEDMIN = AEF = AEF2 = AEFMAX = AEFMIN = DERMAX = DX = EPS1 = EPS2 = 0.0
    FACT = FERMAX = FLOORD = FLOORF = MACHEP = RED = RED2 = REDMAX = REDMIN = REF = REF2 = REFMAX = 0.0
    REFMIN = TOL1 = TOL2 = X1 = X2 = XADMAX = XADMIN = XAFMAX = XAFMIN = XRDMAX = XRDMIN = XRFMAX = 0.0
    XRFMIN = ERR = VALUE = FLOOR = 0.0
    FAILOC = FAILNX = False
    XEV_, oXEV_ = _XEV
    oXEV = oXEV_ - 1
    FEV_, oFEV_ = _FEV
    oFEV = oFEV_ - 1
    DEV_, oDEV_ = _DEV
    oDEV = oDEV_ - 1
    FEV2_, oFEV2_ = _FEV2
    oFEV2 = oFEV2_ - 1
    NEXT = [0]*302
    NEXT2 = [0]*302
    CHECK = [0.0]*302
    CHECKF = [0.0]*302
    CHECKD = [0.0]*302
    def RERR(ERR_f, VALUE_f, FLOOR_f): return ERR_f/max(abs(VALUE_f), FLOOR_f)
    MACHEP = d1mach(([4], 0))
    EPS1 = FOUR*MACHEP
    EPS2 = TEN*MACHEP
    FAIL_[oFAIL] = False
    if KPRINT >= 2:
        _io.write(LOUT, "//10X,'DEVCHK RESULTS'/10X,'--------------'", [])
    for IINT in range(1, NINT + 1):
        X1 = LEFT[IINT-1]
        X2 = RIGHT[IINT-1]
        FACT = max(sqrt(X2 - X1), ONE)
        TOL1 = EPS1*FACT
        TOL2 = EPS2*FACT
        dfdtru(([X1], 0), (F1_, 0), (D1_, 0))
        dfdtru(([X2], 0), (F2_, 0), (D2_, 0))
        if KPRINT >= 3:
            if IINT == 1:
                _io.write(LOUT, "/10X,'DCHFDV ACCURACY TEST'", [])
            _io.write(LOUT, '(/)', [])
            _io.write(LOUT, "10X,A2,' =',1P,D18.10,5X,A2,' =',D18.10", ['X1', X1, 'X2', X2])
            _io.write(LOUT, "10X,A2,' =',1P,D18.10,5X,A2,' =',D18.10", ['F1', F1_[0], 'F2', F2_[0]])
            _io.write(LOUT, "10X,A2,' =',1P,D18.10,5X,A2,' =',D18.10", ['D1', D1_[0], 'D2', D2_[0]])
        if KPRINT >= 2:
            _io.write(LOUT, "/10X,'INTERVAL = (',1P,D12.5,',',D12.5,' ):'", [X1, X2])
        FLOORF = max(min(abs(F1_[0]), abs(F2_[0])), SMALL)
        FLOORD = max(min(abs(D1_[0]), abs(D2_[0])), SMALL)
        XEV_[oXEV+1] = X1
        XEV_[oXEV+2] = X2
        dchfdv(([X1], 0), ([X2], 0), (F1_, 0), (F2_, 0), (D1_, 0), (D2_, 0), ([2], 0), _XEV, (CHECKF, 0), (CHECKD, 0), (NEXT, 0), (IERR_, 0))
        AEF = CHECKF[0] - F1_[0]
        REF = RERR(AEF, F1_[0], FLOORF)
        AEF2 = CHECKF[1] - F2_[0]
        REF2 = RERR(AEF2, F2_[0], FLOORF)
        AED = CHECKD[0] - D1_[0]
        RED = RERR(AED, D1_[0], FLOORD)
        AED2 = CHECKD[1] - D2_[0]
        RED2 = RERR(AED2, D2_[0], FLOORD)
        FAILOC = max(abs(REF), abs(REF2), abs(RED), abs(RED2)) > TOL1
        FAIL_[oFAIL] = FAIL_[oFAIL] or FAILOC
        if KPRINT >= 3:
            _io.write(LOUT, "/' ERRORS AT ENDPOINTS:',40X,'(NEXT =',2I3,')'                    // 1P,4X,'F1:',D13.5,4X,'F2:',D13.5,                                    4X,'D1:',D13.5,4X,'D2:',D13.5", [*NEXT[0:2], AEF, AEF2, AED, AED2])
            _io.write(LOUT, '1P,4(7X,D13.5)', [REF, REF2, RED, RED2])
        if FAILOC and KPRINT >= 2:
            _io.write(LOUT, "/' ***** DCHFDV FAILED TO REPRODUCE ENDPOINT VALUES.'", [])
        dchfev(([X1], 0), ([X2], 0), (F1_, 0), (F2_, 0), (D1_, 0), (D2_, 0), ([2], 0), _XEV, (CHECK, 0), (NEXT, 0), (IERR_, 0))
        FAILOC = CHECK[0] != CHECKF[0] or CHECK[1] != CHECKF[1]
        FAIL_[oFAIL] = FAIL_[oFAIL] or FAILOC
        if FAILOC and KPRINT >= 2:
            _io.write(LOUT, "/' ***** DCHFEV DOES NOT AGREE WITH DCHFDV AT ENDPOINTS.'", [])
        DX = (X2 - X1)/(NPTS - 10)
        for I in range(1, NPTS + 1):
            XEV_[oXEV+I] = X1 + (I - 5)*DX + DX*rand(([0.0], 0))
        dchfdv(([X1], 0), ([X2], 0), (F1_, 0), (F2_, 0), (D1_, 0), (D2_, 0), _NPTS, _XEV, _FEV, _DEV, (NEXT, 0), (IERR_, 0))
        if IERR_[0] != 0:
            FAILOC = True
            if KPRINT >= 2:
                _io.write(LOUT, "/' ***** ERROR ***** DCHFDV RETURNED IERR =',I5", [IERR_[0]])
        else:
            for I in range(1, NPTS + 1):
                dfdtru((XEV_, oXEV+I), (FTRUE_, 0), (DTRUE_, 0))
                AEF = FEV_[oFEV+I] - FTRUE_[0]
                REF = RERR(AEF, FTRUE_[0], FLOORF)
                AED = DEV_[oDEV+I] - DTRUE_[0]
                RED = RERR(AED, DTRUE_[0], FLOORD)
                if I == 1:
                    AEFMIN = AEF
                    AEFMAX = AEF
                    AEDMIN = AED
                    AEDMAX = AED
                    REFMIN = REF
                    REFMAX = REF
                    REDMIN = RED
                    REDMAX = RED
                    XAFMIN = XEV_[oXEV+1]
                    XAFMAX = XEV_[oXEV+1]
                    XADMIN = XEV_[oXEV+1]
                    XADMAX = XEV_[oXEV+1]
                    XRFMIN = XEV_[oXEV+1]
                    XRFMAX = XEV_[oXEV+1]
                    XRDMIN = XEV_[oXEV+1]
                    XRDMAX = XEV_[oXEV+1]
                else:
                    if AEF < AEFMIN:
                        AEFMIN = AEF
                        XAFMIN = XEV_[oXEV+I]
                    elif AEF > AEFMAX:
                        AEFMAX = AEF
                        XAFMAX = XEV_[oXEV+I]
                    if AED < AEDMIN:
                        AEDMIN = AED
                        XADMIN = XEV_[oXEV+I]
                    elif AED > AEDMAX:
                        AEDMAX = AED
                        XADMAX = XEV_[oXEV+I]
                    if REF < REFMIN:
                        REFMIN = REF
                        XRFMIN = XEV_[oXEV+I]
                    elif REF > REFMAX:
                        REFMAX = REF
                        XRFMAX = XEV_[oXEV+I]
                    if RED < REDMIN:
                        REDMIN = RED
                        XRDMIN = XEV_[oXEV+I]
                    elif RED > REDMAX:
                        REDMAX = RED
                        XRDMAX = XEV_[oXEV+I]
            FERMAX = max(abs(REFMAX), abs(REFMIN))
            DERMAX = max(abs(REDMAX), abs(REDMIN))
            FAILNX = NEXT[0] + NEXT[1] != 10
            FAILOC = FAILNX or max(FERMAX, DERMAX) > TOL2
        FAIL_[oFAIL] = FAIL_[oFAIL] or FAILOC
        if KPRINT >= 3:
            _io.write(LOUT, "/' ERRORS AT ',I5,' INTERIOR POINTS + 10 OUTSIDE:',                       15X,'(NEXT =',2I3,')'                                     //30X,'FUNCTION',17X,'DERIVATIVE'                                  /15X,2(11X,'ABS',9X,'REL')", [NPTS - 10, *NEXT[0:2]])
            _io.write(LOUT, "/5X,A3,'IMUM ERROR:  ',1P,2D12.4,2X,2D12.4", ['MIN', AEFMIN, REFMIN, AEDMIN, REDMIN])
            _io.write(LOUT, "5X,'LOCATED AT X =  ',1P,2D12.4,2X,2D12.4", [XAFMIN, XRFMIN, XADMIN, XRDMIN])
            _io.write(LOUT, "/5X,A3,'IMUM ERROR:  ',1P,2D12.4,2X,2D12.4", ['MAX', AEFMAX, REFMAX, AEDMAX, REDMAX])
            _io.write(LOUT, "5X,'LOCATED AT X =  ',1P,2D12.4,2X,2D12.4", [XAFMAX, XRFMAX, XADMAX, XRDMAX])
        if KPRINT >= 2:
            if FAILOC:
                if FERMAX > TOL2:
                    _io.write(LOUT, "/' ***** MAXIMUM RELATIVE ERROR IN ',A1,' =',1P,D12.5,','         /        17X,'EXCEEDS TOLERANCE =',D12.5", ['F', FERMAX, TOL2])
                if DERMAX > TOL2:
                    _io.write(LOUT, "/' ***** MAXIMUM RELATIVE ERROR IN ',A1,' =',1P,D12.5,','         /        17X,'EXCEEDS TOLERANCE =',D12.5", ['D', DERMAX, TOL2])
                if FAILNX:
                    _io.write(LOUT, "/' ***** REPORTED NEXT =',2I5,'   RATHER THAN    4    6'", [*NEXT[0:2]])
            else:
                _io.write(LOUT, "/' DCHFDV RESULTS OK.'", [])
        dchfev(([X1], 0), ([X2], 0), (F1_, 0), (F2_, 0), (D1_, 0), (D2_, 0), _NPTS, _XEV, _FEV2, (NEXT2, 0), (IERR_, 0))
        if IERR_[0] != 0:
            FAILOC = True
            if KPRINT >= 2:
                _io.write(LOUT, "/' ***** ERROR ***** DCHFEV RETURNED IERR =',I5", [IERR_[0]])
        else:
            AEFMAX = abs(FEV2_[oFEV2+1] - FEV_[oFEV+1])
            XAFMAX = XEV_[oXEV+1]
            for I in range(2, NPTS + 1):
                AEF = abs(FEV2_[oFEV2+I] - FEV_[oFEV+I])
                if AEF > AEFMAX:
                    AEFMAX = AEF
                    XAFMAX = XEV_[oXEV+I]
            FAILNX = NEXT2[0] != NEXT[0] or NEXT2[1] != NEXT[1]
            FAILOC = FAILNX or AEFMAX != ZERO
            if KPRINT >= 2:
                if FAILOC:
                    _io.write(LOUT, "/' ***** DCHFEV DID NOT AGREE WITH DCHFDV:'", [])
                    if AEFMAX != ZERO:
                        _io.write(LOUT, "7X,'MAXIMUM DIFFERENCE ',1P,D12.5,                                        '; OCCURRED AT X =',D12.5", [AEFMAX, XAFMAX])
                    if FAILNX:
                        _io.write(LOUT, "7X,'REPORTED NEXT =',2I3,'   RATHER THAN ',2I3", [*NEXT2[0:2], *NEXT[0:2]])
                else:
                    _io.write(LOUT, "/' DCHFEV AGREES WITH DCHFDV.'", [])
        FAIL_[oFAIL] = FAIL_[oFAIL] or FAILOC
    return
