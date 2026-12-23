from .._rt import _idiv
from .d1mach import d1mach
from .dqc25f import dqc25f
from .dqelg import dqelg
from .dqpsrt import dqpsrt

def dqawoe(_F, _A, _B, _OMEGA, _INTEGR, _EPSABS, _EPSREL, _LIMIT, _ICALL, _MAXP1, _RESULT, _ABSERR, _NEVAL, _IER, _LAST, _ALIST, _BLIST, _RLIST, _ELIST, _IORD, _NNLOG, _MOMCOM, _CHEBMO):
    """Calculate an approximation to a given definite integral I = Integral of F(X)*W(X) over (A,B), where W(X) = COS(OMEGA*X) or  W(X)=SIN(OMEGA*X), hopefully satisfying the following claim for accuracy ABS(I-RESULT).LE.MAX(EPSABS,EPSREL*ABS(I))."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    OMEGA = _OMEGA[0][_OMEGA[1]]
    INTEGR_, oINTEGR = _INTEGR
    EPSABS = _EPSABS[0][_EPSABS[1]]
    EPSREL = _EPSREL[0][_EPSREL[1]]
    LIMIT = _LIMIT[0][_LIMIT[1]]
    ICALL = _ICALL[0][_ICALL[1]]
    MAXP1 = _MAXP1[0][_MAXP1[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LAST_, oLAST = _LAST
    MOMCOM_, oMOMCOM = _MOMCOM
    ABSEPS_ = [0.0]
    AREA1_ = [0.0]
    AREA2_ = [0.0]
    DEFAB1_ = [0.0]
    DEFAB2_ = [0.0]
    DEFABS_ = [0.0]
    DOMEGA_ = [0.0]
    ERRMAX_ = [0.0]
    ERROR1_ = [0.0]
    ERROR2_ = [0.0]
    RESABS_ = [0.0]
    RESEPS_ = [0.0]
    MAXERR_ = [0]
    NEV_ = [0]
    NRES_ = [0]
    NRMAX_ = [0]
    NUMRL2_ = [0]
    AREA = AREA12 = A1 = A2 = B1 = B2 = CORREC = DRES = EPMACH = ERLARG = ERLAST = ERRBND = 0.0
    ERRO12 = ERRSUM = ERTEST = OFLOW = SMALL = UFLOW = WIDTH = 0.0
    ID = IERRO = IROFF1 = IROFF2 = IROFF3 = JUPBND = K = KSGN = KTMIN = NRMOM = 0
    EXTRAP = NOEXT = EXTALL = False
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
    NNLOG_, oNNLOG_ = _NNLOG
    oNNLOG = oNNLOG_ - 1
    CHEBMO_, oCHEBMO_ = _CHEBMO
    s1CHEBMO = MAXP1
    oCHEBMO = oCHEBMO_ - s1CHEBMO - 1
    RES3LA = [0.0, 0.0, 0.0]
    RLIST2 = [0.0]*52
    _j = 0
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
    NNLOG_[oNNLOG+1] = 0
    if INTEGR_[oINTEGR] != 1 and INTEGR_[oINTEGR] != 2 or EPSABS <= 0.0 and EPSREL < max(50.0*EPMACH, 5e-29) or ICALL < 1 or MAXP1 < 1:
        IER_[oIER] = 6
    if IER_[oIER] == 6:
        return
    DOMEGA_[0] = abs(OMEGA)
    NRMOM = 0
    if not ICALL > 1:
        MOMCOM_[oMOMCOM] = 0
    dqc25f(_F, _A, _B, (DOMEGA_, 0), _INTEGR, ([NRMOM], 0), _MAXP1, ([0], 0), _RESULT, _ABSERR, _NEVAL, (DEFABS_, 0), (RESABS_, 0), _MOMCOM, _CHEBMO)
    DRES = abs(RESULT_[oRESULT])
    ERRBND = max(EPSABS, EPSREL*DRES)
    RLIST_[oRLIST+1] = RESULT_[oRESULT]
    ELIST_[oELIST+1] = ABSERR_[oABSERR]
    IORD_[oIORD+1] = 1
    if ABSERR_[oABSERR] <= 100.0*EPMACH*DEFABS_[0] and ABSERR_[oABSERR] > ERRBND:
        IER_[oIER] = 2
    if LIMIT == 1:
        IER_[oIER] = 1
    if not (IER_[oIER] != 0 or ABSERR_[oABSERR] <= ERRBND):
        _p1 = 0
        while True:
            if _p1 == 0:
                UFLOW = d1mach(([1], 0))
                OFLOW = d1mach(([2], 0))
                ERRMAX_[0] = ABSERR_[oABSERR]
                MAXERR_[0] = 1
                AREA = RESULT_[oRESULT]
                ERRSUM = ABSERR_[oABSERR]
                ABSERR_[oABSERR] = OFLOW
                NRMAX_[0] = 1
                EXTRAP = False
                NOEXT = False
                IERRO = 0
                IROFF1 = 0
                IROFF2 = 0
                IROFF3 = 0
                KTMIN = 0
                SMALL = abs(B - A)*0.75
                NRES_[0] = 0
                NUMRL2_[0] = 0
                EXTALL = False
                if not 0.5*abs(B - A)*DOMEGA_[0] > 2.0:
                    NUMRL2_[0] = 1
                    EXTALL = True
                    RLIST2[0] = RESULT_[oRESULT]
                if 0.25*abs(B - A)*DOMEGA_[0] <= 2.0:
                    EXTALL = True
                KSGN = -1
                if DRES >= (1.0 - 50.0*EPMACH)*DEFABS_[0]:
                    KSGN = 1
                _r2 = range(2, LIMIT + 1)
                for LAST_[oLAST] in _r2:
                    _p3 = 0
                    while True:
                        if _p3 == 0:
                            NRMOM = NNLOG_[oNNLOG+MAXERR_[0]] + 1
                            A1 = ALIST_[oALIST+MAXERR_[0]]
                            B1 = 0.5*(ALIST_[oALIST+MAXERR_[0]] + BLIST_[oBLIST+MAXERR_[0]])
                            A2 = B1
                            B2 = BLIST_[oBLIST+MAXERR_[0]]
                            ERLAST = ERRMAX_[0]
                            dqc25f(_F, ([A1], 0), ([B1], 0), (DOMEGA_, 0), _INTEGR, ([NRMOM], 0), _MAXP1, ([0], 0), (AREA1_, 0), (ERROR1_, 0), (NEV_, 0), (RESABS_, 0), (DEFAB1_, 0), _MOMCOM, _CHEBMO)
                            NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + NEV_[0]
                            dqc25f(_F, ([A2], 0), ([B2], 0), (DOMEGA_, 0), _INTEGR, ([NRMOM], 0), _MAXP1, ([1], 0), (AREA2_, 0), (ERROR2_, 0), (NEV_, 0), (RESABS_, 0), (DEFAB2_, 0), _MOMCOM, _CHEBMO)
                            NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + NEV_[0]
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
                            NNLOG_[oNNLOG+MAXERR_[0]] = NRMOM
                            NNLOG_[oNNLOG+LAST_[oLAST]] = NRMOM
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
                                _p1 = 170
                                _j = 170
                                break
                            if IER_[oIER] != 0:
                                _p1 = 150
                                _j = 150
                                break
                            if not (LAST_[oLAST] == 2 and EXTALL):
                                _p4 = 0
                                while True:
                                    if _p4 == 0:
                                        if NOEXT:
                                            _j = 140
                                            break
                                        if EXTALL:
                                            ERLARG = ERLARG - ERLAST
                                            if abs(B1 - A1) > SMALL:
                                                ERLARG = ERLARG + ERRO12
                                            if EXTRAP:
                                                _p4 = 70
                                                continue
                                        WIDTH = abs(BLIST_[oBLIST+MAXERR_[0]] - ALIST_[oALIST+MAXERR_[0]])
                                        if WIDTH > SMALL:
                                            _j = 140
                                            break
                                        if not EXTALL:
                                            SMALL = SMALL*0.5
                                            if 0.25*WIDTH*DOMEGA_[0] > 2.0:
                                                _j = 140
                                                break
                                            EXTALL = True
                                            _p3 = 130
                                            _j = 130
                                            break
                                        EXTRAP = True
                                        NRMAX_[0] = 2
                                        _p4 = 70
                                    if _p4 == 70:
                                        if not (IERRO == 3 or ERLARG <= ERTEST):
                                            JUPBND = LAST_[oLAST]
                                            if LAST_[oLAST] > _idiv(LIMIT, 2) + 2:
                                                JUPBND = LIMIT + 3 - LAST_[oLAST]
                                            ID = NRMAX_[0]
                                            for K in range(ID, JUPBND + 1):
                                                MAXERR_[0] = IORD_[oIORD+NRMAX_[0]]
                                                ERRMAX_[0] = ELIST_[oELIST+MAXERR_[0]]
                                                if abs(BLIST_[oBLIST+MAXERR_[0]] - ALIST_[oALIST+MAXERR_[0]]) > SMALL:
                                                    _j = 140
                                                    break
                                                NRMAX_[0] = NRMAX_[0] + 1
                                            if _j: break
                                        NUMRL2_[0] = NUMRL2_[0] + 1
                                        RLIST2[NUMRL2_[0]-1] = AREA
                                        if not NUMRL2_[0] < 3:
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
                                                    _p1 = 150
                                                    _j = 150
                                                    break
                                            if NUMRL2_[0] == 1:
                                                NOEXT = True
                                            if IER_[oIER] == 5:
                                                _p1 = 150
                                                _j = 150
                                                break
                                        MAXERR_[0] = IORD_[oIORD+1]
                                        ERRMAX_[0] = ELIST_[oELIST+MAXERR_[0]]
                                        NRMAX_[0] = 1
                                        EXTRAP = False
                                        SMALL = SMALL*0.5
                                        ERLARG = ERRSUM
                                        _j = 140
                                        break
                                    break
                                if _j in (130,):
                                    _j = 0; continue
                                if _j: break
                            SMALL = SMALL*0.5
                            NUMRL2_[0] = NUMRL2_[0] + 1
                            RLIST2[NUMRL2_[0]-1] = AREA
                            _p3 = 130
                        if _p3 == 130:
                            ERTEST = ERRBND
                            ERLARG = ERRSUM
                        break
                    if _j in (140,):
                        _j = 0; continue
                    if _j: break
                else: LAST_[oLAST] = _r2.start + len(_r2)*_r2.step
                if _j:
                    _j = 0; continue
                _p1 = 150
            if _p1 == 150:
                if not (ABSERR_[oABSERR] == OFLOW or NRES_[0] == 0):
                    _p5 = 0
                    while True:
                        if _p5 == 0:
                            if IER_[oIER] + IERRO != 0:
                                if IERRO == 3:
                                    ABSERR_[oABSERR] = ABSERR_[oABSERR] + CORREC
                                if IER_[oIER] == 0:
                                    IER_[oIER] = 3
                                if not (RESULT_[oRESULT] != 0.0 and AREA != 0.0):
                                    if ABSERR_[oABSERR] > ERRSUM:
                                        _p1 = 170
                                        _j = 170
                                        break
                                    if AREA == 0.0:
                                        _p1 = 190
                                        _j = 190
                                        break
                                    _p5 = 165
                                    continue
                                if ABSERR_[oABSERR]/abs(RESULT_[oRESULT]) > ERRSUM/abs(AREA):
                                    _p1 = 170
                                    _j = 170
                                    break
                            _p5 = 165
                        if _p5 == 165:
                            if KSGN == -1 and max(abs(RESULT_[oRESULT]), abs(AREA)) <= DEFABS_[0]*0.01:
                                _p1 = 190
                                _j = 190
                                break
                            if 0.01 > RESULT_[oRESULT]/AREA or RESULT_[oRESULT]/AREA > 100.0 or ERRSUM >= abs(AREA):
                                IER_[oIER] = 6
                            _p1 = 190
                            _j = 190
                            break
                        break
                    if _j:
                        _j = 0; continue
                _p1 = 170
            if _p1 == 170:
                RESULT_[oRESULT] = 0.0
                for K in range(1, LAST_[oLAST] + 1):
                    RESULT_[oRESULT] = RESULT_[oRESULT] + RLIST_[oRLIST+K]
                ABSERR_[oABSERR] = ERRSUM
                _p1 = 190
            if _p1 == 190:
                if IER_[oIER] > 2:
                    IER_[oIER] = IER_[oIER] - 1
            break
    if INTEGR_[oINTEGR] == 2 and OMEGA < 0.0:
        RESULT_[oRESULT] = -RESULT_[oRESULT]
    return
