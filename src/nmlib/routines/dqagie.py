from .._rt import _idiv
from .d1mach import d1mach
from .dqelg import dqelg
from .dqk15i import dqk15i
from .dqpsrt import dqpsrt

def dqagie(_F, _BOUND, _INF, _EPSABS, _EPSREL, _LIMIT, _RESULT, _ABSERR, _NEVAL, _IER, _ALIST, _BLIST, _RLIST, _ELIST, _IORD, _LAST):
    """The routine calculates an approximation result to a given integral   I = Integral of F over (BOUND,+INFINITY) or I = Integral of F over (-INFINITY,BOUND) or I = Integral of F over (-INFINITY,+INFINITY), hopefully satisfying following claim for accuracy ABS(I-RESULT).LE.MAX(EPSABS,EPSREL*ABS(I))"""
    BOUND = _BOUND[0][_BOUND[1]]
    INF = _INF[0][_INF[1]]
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
    RESABS_ = [0.0]
    RESEPS_ = [0.0]
    MAXERR_ = [0]
    NRES_ = [0]
    NRMAX_ = [0]
    NUMRL2_ = [0]
    AREA = AREA12 = A1 = A2 = BOUN = B1 = B2 = CORREC = DRES = EPMACH = ERLARG = ERLAST = 0.0
    ERRBND = ERRO12 = ERRSUM = ERTEST = OFLOW = SMALL = UFLOW = 0.0
    ID = IERRO = IROFF1 = IROFF2 = IROFF3 = JUPBND = K = KSGN = KTMIN = 0
    EXTRAP = NOEXT = False
    ALIST_, oALIST_ = _ALIST
    oALIST = oALIST_ - 1
    BLIST_, oBLIST_ = _BLIST
    oBLIST = oBLIST_ - 1
    RLIST_, oRLIST_ = _RLIST
    oRLIST = oRLIST_ - 1
    ELIST_, oELIST_ = _ELIST
    oELIST = oELIST_ - 1
    IORD_, oIORD_ = _IORD
    oIORD = oIORD_ - 1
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
            ALIST_[oALIST+1] = 0.0
            BLIST_[oBLIST+1] = 1.0
            RLIST_[oRLIST+1] = 0.0
            ELIST_[oELIST+1] = 0.0
            IORD_[oIORD+1] = 0
            if EPSABS <= 0.0 and EPSREL < max(50.0*EPMACH, 5e-29):
                IER_[oIER] = 6
            if IER_[oIER] == 6:
                return
            BOUN = BOUND
            if INF == 2:
                BOUN = 0.0
            dqk15i(_F, ([BOUN], 0), _INF, ([0.0], 0), ([1.0], 0), _RESULT, _ABSERR, (DEFABS_, 0), (RESABS_, 0))
            LAST_[oLAST] = 1
            RLIST_[oRLIST+1] = RESULT_[oRESULT]
            ELIST_[oELIST+1] = ABSERR_[oABSERR]
            IORD_[oIORD+1] = 1
            DRES = abs(RESULT_[oRESULT])
            ERRBND = max(EPSABS, EPSREL*DRES)
            if ABSERR_[oABSERR] <= 100.0*EPMACH*DEFABS_[0] and ABSERR_[oABSERR] > ERRBND:
                IER_[oIER] = 2
            if LIMIT == 1:
                IER_[oIER] = 1
            if not (IER_[oIER] != 0 or ABSERR_[oABSERR] <= ERRBND and ABSERR_[oABSERR] != RESABS_[0] or ABSERR_[oABSERR] == 0.0):
                _p2 = 0
                while True:
                    if _p2 == 0:
                        UFLOW = d1mach(([1], 0))
                        OFLOW = d1mach(([2], 0))
                        RLIST2[0] = RESULT_[oRESULT]
                        ERRMAX_[0] = ABSERR_[oABSERR]
                        MAXERR_[0] = 1
                        AREA = RESULT_[oRESULT]
                        ERRSUM = ABSERR_[oABSERR]
                        ABSERR_[oABSERR] = OFLOW
                        NRMAX_[0] = 1
                        NRES_[0] = 0
                        KTMIN = 0
                        NUMRL2_[0] = 2
                        EXTRAP = False
                        NOEXT = False
                        IERRO = 0
                        IROFF1 = 0
                        IROFF2 = 0
                        IROFF3 = 0
                        KSGN = -1
                        if DRES >= (1.0 - 50.0*EPMACH)*DEFABS_[0]:
                            KSGN = 1
                        _r3 = range(2, LIMIT + 1)
                        for LAST_[oLAST] in _r3:
                            A1 = ALIST_[oALIST+MAXERR_[0]]
                            B1 = 0.5*(ALIST_[oALIST+MAXERR_[0]] + BLIST_[oBLIST+MAXERR_[0]])
                            A2 = B1
                            B2 = BLIST_[oBLIST+MAXERR_[0]]
                            ERLAST = ERRMAX_[0]
                            dqk15i(_F, ([BOUN], 0), _INF, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (RESABS_, 0), (DEFAB1_, 0))
                            dqk15i(_F, ([BOUN], 0), _INF, ([A2], 0), ([B2], 0), (AREA2_, 0), (ERROR2_, 0), (RESABS_, 0), (DEFAB2_, 0))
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
                                _p2 = 115
                                _j = 115
                                break
                            if IER_[oIER] != 0:
                                _p2 = 100
                                _j = 100
                                break
                            if LAST_[oLAST] != 2:
                                if NOEXT:
                                    continue
                                ERLARG = ERLARG - ERLAST
                                if abs(B1 - A1) > SMALL:
                                    ERLARG = ERLARG + ERRO12
                                if not EXTRAP:
                                    if abs(BLIST_[oBLIST+MAXERR_[0]] - ALIST_[oALIST+MAXERR_[0]]) > SMALL:
                                        continue
                                    EXTRAP = True
                                    NRMAX_[0] = 2
                                if not (IERRO == 3 or ERLARG <= ERTEST):
                                    ID = NRMAX_[0]
                                    JUPBND = LAST_[oLAST]
                                    if LAST_[oLAST] > 2 + _idiv(LIMIT, 2):
                                        JUPBND = LIMIT + 3 - LAST_[oLAST]
                                    for K in range(ID, JUPBND + 1):
                                        MAXERR_[0] = IORD_[oIORD+NRMAX_[0]]
                                        ERRMAX_[0] = ELIST_[oELIST+MAXERR_[0]]
                                        if abs(BLIST_[oBLIST+MAXERR_[0]] - ALIST_[oALIST+MAXERR_[0]]) > SMALL:
                                            _j = 90
                                            break
                                        NRMAX_[0] = NRMAX_[0] + 1
                                    if _j:
                                        _j = 0; continue
                                NUMRL2_[0] = NUMRL2_[0] + 1
                                RLIST2[NUMRL2_[0]-1] = AREA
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
                                    if ABSERR_[oABSERR] <= ERTEST:
                                        _p2 = 100
                                        _j = 100
                                        break
                                if NUMRL2_[0] == 1:
                                    NOEXT = True
                                if IER_[oIER] == 5:
                                    _p2 = 100
                                    _j = 100
                                    break
                                MAXERR_[0] = IORD_[oIORD+1]
                                ERRMAX_[0] = ELIST_[oELIST+MAXERR_[0]]
                                NRMAX_[0] = 1
                                EXTRAP = False
                                SMALL = SMALL*0.5
                                ERLARG = ERRSUM
                            else:
                                SMALL = 0.375
                                ERLARG = ERRSUM
                                ERTEST = ERRBND
                                RLIST2[1] = AREA
                        else: LAST_[oLAST] = _r3.start + len(_r3)*_r3.step
                        if _j:
                            _j = 0; continue
                        _p2 = 100
                    if _p2 == 100:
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
                                                _p2 = 115
                                                _j = 115
                                                break
                                            if AREA == 0.0:
                                                _p1 = 130
                                                _j = 130
                                                break
                                            _p4 = 110
                                            continue
                                        if ABSERR_[oABSERR]/abs(RESULT_[oRESULT]) > ERRSUM/abs(AREA):
                                            _p2 = 115
                                            _j = 115
                                            break
                                    _p4 = 110
                                if _p4 == 110:
                                    if KSGN == -1 and max(abs(RESULT_[oRESULT]), abs(AREA)) <= DEFABS_[0]*0.01:
                                        _p1 = 130
                                        _j = 130
                                        break
                                    if 0.01 > RESULT_[oRESULT]/AREA or RESULT_[oRESULT]/AREA > 100.0 or ERRSUM > abs(AREA):
                                        IER_[oIER] = 6
                                    _p1 = 130
                                    _j = 130
                                    break
                                break
                            if _j in (115,):
                                _j = 0; continue
                            if _j: break
                        _p2 = 115
                    if _p2 == 115:
                        RESULT_[oRESULT] = 0.0
                        for K in range(1, LAST_[oLAST] + 1):
                            RESULT_[oRESULT] = RESULT_[oRESULT] + RLIST_[oRLIST+K]
                        ABSERR_[oABSERR] = ERRSUM
                    break
                if _j:
                    _j = 0; continue
            _p1 = 130
        if _p1 == 130:
            NEVAL_[oNEVAL] = 30*LAST_[oLAST] - 15
            if INF == 2:
                NEVAL_[oNEVAL] = 2*NEVAL_[oNEVAL]
            if IER_[oIER] > 2:
                IER_[oIER] = IER_[oIER] - 1
            return
        break
