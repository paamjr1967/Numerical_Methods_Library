from .._rt import _idiv
from .d1mach import d1mach
from .dqelg import dqelg
from .dqk21 import dqk21
from .dqpsrt import dqpsrt

def dqagpe(_F, _A, _B, _NPTS2, _POINTS, _EPSABS, _EPSREL, _LIMIT, _RESULT, _ABSERR, _NEVAL, _IER, _ALIST, _BLIST, _RLIST, _ELIST, _PTS, _IORD, _LEVEL, _NDIN, _LAST):
    """Approximate a given definite integral I = Integral of F over (A,B), hopefully satisfying the accuracy claim: ABS(I-RESULT).LE.MAX(EPSABS,EPSREL*ABS(I)). Break points of the integration interval, where local difficulties of the integrand may occur (e.g. singularities or discontinuities) are provided by the user."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    NPTS2 = _NPTS2[0][_NPTS2[1]]
    EPSABS = _EPSABS[0][_EPSABS[1]]
    EPSREL = _EPSREL[0][_EPSREL[1]]
    LIMIT = _LIMIT[0][_LIMIT[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LAST_, oLAST = _LAST
    ABSEPS_ = [0.0]
    AREA1_ = [0.0]
    AREA2_ = [0.0]
    DEFABS_ = [0.0]
    DEFAB1_ = [0.0]
    DEFAB2_ = [0.0]
    ERRMAX_ = [0.0]
    ERROR1_ = [0.0]
    ERROR2_ = [0.0]
    RESA_ = [0.0]
    RESEPS_ = [0.0]
    MAXERR_ = [0]
    NRES_ = [0]
    NRMAX_ = [0]
    NUMRL2_ = [0]
    AREA = AREA12 = A1 = A2 = B1 = B2 = CORREC = DRES = EPMACH = ERLARG = ERLAST = ERRBND = 0.0
    ERRO12 = ERRSUM = ERTEST = OFLOW = RESABS = SIGN = TEMP = UFLOW = 0.0
    I = ID = IERRO = IND1 = IND2 = IP1 = IROFF1 = IROFF2 = IROFF3 = J = JLOW = JUPBND = 0
    K = KSGN = KTMIN = LEVCUR = LEVMAX = NINT = NINTP1 = NPTS = 0
    EXTRAP = NOEXT = False
    POINTS_, oPOINTS_ = _POINTS
    oPOINTS = oPOINTS_ - 1
    ALIST_, oALIST_ = _ALIST
    oALIST = oALIST_ - 1
    BLIST_, oBLIST_ = _BLIST
    oBLIST = oBLIST_ - 1
    RLIST_, oRLIST_ = _RLIST
    oRLIST = oRLIST_ - 1
    ELIST_, oELIST_ = _ELIST
    oELIST = oELIST_ - 1
    PTS_, oPTS_ = _PTS
    oPTS = oPTS_ - 1
    IORD_, oIORD_ = _IORD
    oIORD = oIORD_ - 1
    LEVEL_, oLEVEL_ = _LEVEL
    oLEVEL = oLEVEL_ - 1
    NDIN_, oNDIN_ = _NDIN
    oNDIN = oNDIN_ - 1
    RES3LA = [0.0, 0.0, 0.0]
    RLIST2 = [0.0]*52
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            EPMACH = d1mach(([4], 0))
            IER_[oIER] = 0
            NEVAL_[oNEVAL] = 0
            LAST_[oLAST] = 0
            RESULT_[oRESULT] = 0.0
            ABSERR_[oABSERR] = 0.0
            ALIST_[oALIST+1] = A
            BLIST_[oBLIST+1] = B
            RLIST_[oRLIST+1] = 0.0
            ELIST_[oELIST+1] = 0.0
            IORD_[oIORD+1] = 0
            LEVEL_[oLEVEL+1] = 0
            NPTS = NPTS2 - 2
            if NPTS2 < 2 or LIMIT <= NPTS or EPSABS <= 0.0 and EPSREL < max(50.0*EPMACH, 5e-29):
                IER_[oIER] = 6
            if IER_[oIER] == 6:
                return
            SIGN = 1.0
            if A > B:
                SIGN = -1.0
            PTS_[oPTS+1] = min(A, B)
            if NPTS != 0:
                for I in range(1, NPTS + 1):
                    PTS_[oPTS+I+1] = POINTS_[oPOINTS+I]
            PTS_[oPTS+NPTS+2] = max(A, B)
            NINT = NPTS + 1
            A1 = PTS_[oPTS+1]
            if NPTS != 0:
                NINTP1 = NINT + 1
                for I in range(1, NINT + 1):
                    IP1 = I + 1
                    for J in range(IP1, NINTP1 + 1):
                        if not PTS_[oPTS+I] <= PTS_[oPTS+J]:
                            TEMP = PTS_[oPTS+I]
                            PTS_[oPTS+I] = PTS_[oPTS+J]
                            PTS_[oPTS+J] = TEMP
                if PTS_[oPTS+1] != min(A, B) or PTS_[oPTS+NINTP1] != max(A, B):
                    IER_[oIER] = 6
                if IER_[oIER] == 6:
                    return
            RESABS = 0.0
            for I in range(1, NINT + 1):
                B1 = PTS_[oPTS+I+1]
                dqk21(_F, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (DEFABS_, 0), (RESA_, 0))
                ABSERR_[oABSERR] = ABSERR_[oABSERR] + ERROR1_[0]
                RESULT_[oRESULT] = RESULT_[oRESULT] + AREA1_[0]
                NDIN_[oNDIN+I] = 0
                if ERROR1_[0] == RESA_[0] and ERROR1_[0] != 0.0:
                    NDIN_[oNDIN+I] = 1
                RESABS = RESABS + DEFABS_[0]
                LEVEL_[oLEVEL+I] = 0
                ELIST_[oELIST+I] = ERROR1_[0]
                ALIST_[oALIST+I] = A1
                BLIST_[oBLIST+I] = B1
                RLIST_[oRLIST+I] = AREA1_[0]
                IORD_[oIORD+I] = I
                A1 = B1
            ERRSUM = 0.0
            for I in range(1, NINT + 1):
                if NDIN_[oNDIN+I] == 1:
                    ELIST_[oELIST+I] = ABSERR_[oABSERR]
                ERRSUM = ERRSUM + ELIST_[oELIST+I]
            LAST_[oLAST] = NINT
            NEVAL_[oNEVAL] = 21*NINT
            DRES = abs(RESULT_[oRESULT])
            ERRBND = max(EPSABS, EPSREL*DRES)
            if ABSERR_[oABSERR] <= 100.0*EPMACH*RESABS and ABSERR_[oABSERR] > ERRBND:
                IER_[oIER] = 2
            if NINT != 1:
                for I in range(1, NPTS + 1):
                    JLOW = I + 1
                    IND1 = IORD_[oIORD+I]
                    for J in range(JLOW, NINT + 1):
                        IND2 = IORD_[oIORD+J]
                        if not ELIST_[oELIST+IND1] > ELIST_[oELIST+IND2]:
                            IND1 = IND2
                            K = J
                    if IND1 != IORD_[oIORD+I]:
                        IORD_[oIORD+K] = IORD_[oIORD+I]
                        IORD_[oIORD+I] = IND1
                if LIMIT < NPTS2:
                    IER_[oIER] = 1
            if IER_[oIER] != 0 or ABSERR_[oABSERR] <= ERRBND:
                return
            RLIST2[0] = RESULT_[oRESULT]
            MAXERR_[0] = IORD_[oIORD+1]
            ERRMAX_[0] = ELIST_[oELIST+MAXERR_[0]]
            AREA = RESULT_[oRESULT]
            NRMAX_[0] = 1
            NRES_[0] = 0
            NUMRL2_[0] = 1
            KTMIN = 0
            EXTRAP = False
            NOEXT = False
            ERLARG = ERRSUM
            ERTEST = ERRBND
            LEVMAX = 1
            IROFF1 = 0
            IROFF2 = 0
            IROFF3 = 0
            IERRO = 0
            UFLOW = d1mach(([1], 0))
            OFLOW = d1mach(([2], 0))
            ABSERR_[oABSERR] = OFLOW
            KSGN = -1
            if DRES >= (1.0 - 50.0*EPMACH)*RESABS:
                KSGN = 1
            _r2 = range(NPTS2, LIMIT + 1)
            for LAST_[oLAST] in _r2:
                LEVCUR = LEVEL_[oLEVEL+MAXERR_[0]] + 1
                A1 = ALIST_[oALIST+MAXERR_[0]]
                B1 = 0.5*(ALIST_[oALIST+MAXERR_[0]] + BLIST_[oBLIST+MAXERR_[0]])
                A2 = B1
                B2 = BLIST_[oBLIST+MAXERR_[0]]
                ERLAST = ERRMAX_[0]
                dqk21(_F, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (RESA_, 0), (DEFAB1_, 0))
                dqk21(_F, ([A2], 0), ([B2], 0), (AREA2_, 0), (ERROR2_, 0), (RESA_, 0), (DEFAB2_, 0))
                NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + 42
                AREA12 = AREA1_[0] + AREA2_[0]
                ERRO12 = ERROR1_[0] + ERROR2_[0]
                ERRSUM = ERRSUM + ERRO12 - ERRMAX_[0]
                AREA = AREA + AREA12 - RLIST_[oRLIST+MAXERR_[0]]
                if not (DEFAB1_[0] == ERROR1_[0] or DEFAB2_[0] == ERROR2_[0]):
                    if not (abs(RLIST_[oRLIST+MAXERR_[0]] - AREA12) > 1e-05*abs(AREA12) or ERRO12 < 0.99*ERRMAX_[0]):
                        if EXTRAP:
                            IROFF2 = IROFF2 + 1
                        if not EXTRAP:
                            IROFF1 = IROFF1 + 1
                    if LAST_[oLAST] > 10 and ERRO12 > ERRMAX_[0]:
                        IROFF3 = IROFF3 + 1
                LEVEL_[oLEVEL+MAXERR_[0]] = LEVCUR
                LEVEL_[oLEVEL+LAST_[oLAST]] = LEVCUR
                RLIST_[oRLIST+MAXERR_[0]] = AREA1_[0]
                RLIST_[oRLIST+LAST_[oLAST]] = AREA2_[0]
                ERRBND = max(EPSABS, EPSREL*abs(AREA))
                if IROFF1 + IROFF2 >= 10 or IROFF3 >= 20:
                    IER_[oIER] = 2
                if IROFF2 >= 5:
                    IERRO = 3
                if LAST_[oLAST] == LIMIT:
                    IER_[oIER] = 1
                if max(abs(A1), abs(B2)) <= (1.0 + 100.0*EPMACH)*(abs(A2) + 1000.0*UFLOW):
                    IER_[oIER] = 4
                if not ERROR2_[0] > ERROR1_[0]:
                    ALIST_[oALIST+LAST_[oLAST]] = A2
                    BLIST_[oBLIST+MAXERR_[0]] = B1
                    BLIST_[oBLIST+LAST_[oLAST]] = B2
                    ELIST_[oELIST+MAXERR_[0]] = ERROR1_[0]
                    ELIST_[oELIST+LAST_[oLAST]] = ERROR2_[0]
                else:
                    ALIST_[oALIST+MAXERR_[0]] = A2
                    ALIST_[oALIST+LAST_[oLAST]] = A1
                    BLIST_[oBLIST+LAST_[oLAST]] = B1
                    RLIST_[oRLIST+MAXERR_[0]] = AREA2_[0]
                    RLIST_[oRLIST+LAST_[oLAST]] = AREA1_[0]
                    ELIST_[oELIST+MAXERR_[0]] = ERROR2_[0]
                    ELIST_[oELIST+LAST_[oLAST]] = ERROR1_[0]
                dqpsrt(_LIMIT, _LAST, (MAXERR_, 0), (ERRMAX_, 0), _ELIST, _IORD, (NRMAX_, 0))
                if ERRSUM <= ERRBND:
                    _p1 = 190
                    _j = 190
                    break
                if IER_[oIER] != 0:
                    _p1 = 170
                    _j = 170
                    break
                if not NOEXT:
                    ERLARG = ERLARG - ERLAST
                    if LEVCUR + 1 <= LEVMAX:
                        ERLARG = ERLARG + ERRO12
                    if not EXTRAP:
                        if LEVEL_[oLEVEL+MAXERR_[0]] + 1 <= LEVMAX:
                            continue
                        EXTRAP = True
                        NRMAX_[0] = 2
                    if not (IERRO == 3 or ERLARG <= ERTEST):
                        ID = NRMAX_[0]
                        JUPBND = LAST_[oLAST]
                        if LAST_[oLAST] > 2 + _idiv(LIMIT, 2):
                            JUPBND = LIMIT + 3 - LAST_[oLAST]
                        _r3 = range(ID, JUPBND + 1)
                        for K in _r3:
                            MAXERR_[0] = IORD_[oIORD+NRMAX_[0]]
                            ERRMAX_[0] = ELIST_[oELIST+MAXERR_[0]]
                            if LEVEL_[oLEVEL+MAXERR_[0]] + 1 <= LEVMAX:
                                _j = 160
                                break
                            NRMAX_[0] = NRMAX_[0] + 1
                        else: K = _r3.start + len(_r3)*_r3.step
                        if _j:
                            _j = 0; continue
                    NUMRL2_[0] = NUMRL2_[0] + 1
                    RLIST2[NUMRL2_[0]-1] = AREA
                    if not NUMRL2_[0] <= 2:
                        dqelg((NUMRL2_, 0), (RLIST2, 0), (RESEPS_, 0), (ABSEPS_, 0), (RES3LA, 0), (NRES_, 0))
                        KTMIN = KTMIN + 1
                        if KTMIN > 5 and ABSERR_[oABSERR] < 0.001*ERRSUM:
                            IER_[oIER] = 5
                        if not ABSEPS_[0] >= ABSERR_[oABSERR]:
                            KTMIN = 0
                            ABSERR_[oABSERR] = ABSEPS_[0]
                            RESULT_[oRESULT] = RESEPS_[0]
                            CORREC = ERLARG
                            ERTEST = max(EPSABS, EPSREL*abs(RESEPS_[0]))
                            if ABSERR_[oABSERR] < ERTEST:
                                _p1 = 170
                                _j = 170
                                break
                        if NUMRL2_[0] == 1:
                            NOEXT = True
                        if IER_[oIER] >= 5:
                            _p1 = 170
                            _j = 170
                            break
                    MAXERR_[0] = IORD_[oIORD+1]
                    ERRMAX_[0] = ELIST_[oELIST+MAXERR_[0]]
                    NRMAX_[0] = 1
                    EXTRAP = False
                    LEVMAX = LEVMAX + 1
                    ERLARG = ERRSUM
            else: LAST_[oLAST] = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            _p1 = 170
        if _p1 == 170:
            if ABSERR_[oABSERR] != OFLOW:
                _p4 = 0
                while True:
                    if _p4 == 0:
                        if IER_[oIER] + IERRO != 0:
                            if IERRO == 3:
                                ABSERR_[oABSERR] = ABSERR_[oABSERR] + CORREC
                            if IER_[oIER] == 0:
                                IER_[oIER] = 3
                            if not (RESULT_[oRESULT] != 0.0 and AREA != 0.0):
                                if ABSERR_[oABSERR] > ERRSUM:
                                    _p1 = 190
                                    _j = 190
                                    break
                                if AREA == 0.0:
                                    _p1 = 210
                                    _j = 210
                                    break
                                _p4 = 180
                                continue
                            if ABSERR_[oABSERR]/abs(RESULT_[oRESULT]) > ERRSUM/abs(AREA):
                                _p1 = 190
                                _j = 190
                                break
                        _p4 = 180
                    if _p4 == 180:
                        if KSGN == -1 and max(abs(RESULT_[oRESULT]), abs(AREA)) <= DEFABS_[0]*0.01:
                            _p1 = 210
                            _j = 210
                            break
                        if 0.01 > RESULT_[oRESULT]/AREA or RESULT_[oRESULT]/AREA > 100.0 or ERRSUM > abs(AREA):
                            IER_[oIER] = 6
                        _p1 = 210
                        _j = 210
                        break
                    break
                if _j:
                    _j = 0; continue
            _p1 = 190
        if _p1 == 190:
            RESULT_[oRESULT] = 0.0
            _r5 = range(1, LAST_[oLAST] + 1)
            for K in _r5:
                RESULT_[oRESULT] = RESULT_[oRESULT] + RLIST_[oRLIST+K]
            else: K = _r5.start + len(_r5)*_r5.step
            ABSERR_[oABSERR] = ERRSUM
            _p1 = 210
        if _p1 == 210:
            if IER_[oIER] > 2:
                IER_[oIER] = IER_[oIER] - 1
            RESULT_[oRESULT] = RESULT_[oRESULT]*SIGN
            return
        break
