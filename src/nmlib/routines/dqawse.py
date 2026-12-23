from .d1mach import d1mach
from .dqc25s import dqc25s
from .dqmomo import dqmomo
from .dqpsrt import dqpsrt

def dqawse(_F, _A, _B, _ALFA, _BETA, _INTEGR, _EPSABS, _EPSREL, _LIMIT, _RESULT, _ABSERR, _NEVAL, _IER, _ALIST, _BLIST, _RLIST, _ELIST, _IORD, _LAST):
    """The routine calculates an approximation result to a given definite integral I = Integral of F*W over (A,B), (where W shows a singular behaviour at the end points, see parameter INTEGR). Hopefully satisfying following claim for accuracy ABS(I-RESULT).LE.MAX(EPSABS,EPSREL*ABS(I))."""
    A_, oA = _A
    B_, oB = _B
    ALFA_, oALFA = _ALFA
    BETA_, oBETA = _BETA
    INTEGR_, oINTEGR = _INTEGR
    EPSABS = _EPSABS[0][_EPSABS[1]]
    EPSREL = _EPSREL[0][_EPSREL[1]]
    LIMIT = _LIMIT[0][_LIMIT[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LAST_, oLAST = _LAST
    AREA1_ = [0.0]
    AREA2_ = [0.0]
    ERRMAX_ = [0.0]
    ERROR1_ = [0.0]
    ERROR2_ = [0.0]
    RESAS1_ = [0.0]
    RESAS2_ = [0.0]
    MAXERR_ = [0]
    NEV_ = [0]
    NRMAX_ = [0]
    AREA = AREA12 = A1 = A2 = B1 = B2 = CENTRE = EPMACH = ERRBND = ERRO12 = ERRSUM = UFLOW = 0.0
    IROFF1 = IROFF2 = K = 0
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
    RG = [0.0]*25
    RH = [0.0]*25
    RI = [0.0]*25
    RJ = [0.0]*25
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            EPMACH = d1mach(([4], 0))
            UFLOW = d1mach(([1], 0))
            IER_[oIER] = 6
            NEVAL_[oNEVAL] = 0
            LAST_[oLAST] = 0
            RLIST_[oRLIST+1] = 0.0
            ELIST_[oELIST+1] = 0.0
            IORD_[oIORD+1] = 0
            RESULT_[oRESULT] = 0.0
            ABSERR_[oABSERR] = 0.0
            if B_[oB] <= A_[oA] or EPSABS == 0.0 and EPSREL < max(50.0*EPMACH, 5e-29) or ALFA_[oALFA] <= -1.0 or BETA_[oBETA] <= -1.0 or INTEGR_[oINTEGR] < 1 or INTEGR_[oINTEGR] > 4 or LIMIT < 2:
                return
            IER_[oIER] = 0
            dqmomo(_ALFA, _BETA, (RI, 0), (RJ, 0), (RG, 0), (RH, 0), _INTEGR)
            CENTRE = 0.5*(B_[oB] + A_[oA])
            dqc25s(_F, _A, _B, _A, ([CENTRE], 0), _ALFA, _BETA, (RI, 0), (RJ, 0), (RG, 0), (RH, 0), (AREA1_, 0), (ERROR1_, 0), (RESAS1_, 0), _INTEGR, (NEV_, 0))
            NEVAL_[oNEVAL] = NEV_[0]
            dqc25s(_F, _A, _B, ([CENTRE], 0), _B, _ALFA, _BETA, (RI, 0), (RJ, 0), (RG, 0), (RH, 0), (AREA2_, 0), (ERROR2_, 0), (RESAS2_, 0), _INTEGR, (NEV_, 0))
            LAST_[oLAST] = 2
            NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + NEV_[0]
            RESULT_[oRESULT] = AREA1_[0] + AREA2_[0]
            ABSERR_[oABSERR] = ERROR1_[0] + ERROR2_[0]
            ERRBND = max(EPSABS, EPSREL*abs(RESULT_[oRESULT]))
            if not ERROR2_[0] > ERROR1_[0]:
                ALIST_[oALIST+1] = A_[oA]
                ALIST_[oALIST+2] = CENTRE
                BLIST_[oBLIST+1] = CENTRE
                BLIST_[oBLIST+2] = B_[oB]
                RLIST_[oRLIST+1] = AREA1_[0]
                RLIST_[oRLIST+2] = AREA2_[0]
                ELIST_[oELIST+1] = ERROR1_[0]
                ELIST_[oELIST+2] = ERROR2_[0]
            else:
                ALIST_[oALIST+1] = CENTRE
                ALIST_[oALIST+2] = A_[oA]
                BLIST_[oBLIST+1] = B_[oB]
                BLIST_[oBLIST+2] = CENTRE
                RLIST_[oRLIST+1] = AREA2_[0]
                RLIST_[oRLIST+2] = AREA1_[0]
                ELIST_[oELIST+1] = ERROR2_[0]
                ELIST_[oELIST+2] = ERROR1_[0]
            IORD_[oIORD+1] = 1
            IORD_[oIORD+2] = 2
            if LIMIT == 2:
                IER_[oIER] = 1
            if ABSERR_[oABSERR] <= ERRBND or IER_[oIER] == 1:
                return
            ERRMAX_[0] = ELIST_[oELIST+1]
            MAXERR_[0] = 1
            NRMAX_[0] = 1
            AREA = RESULT_[oRESULT]
            ERRSUM = ABSERR_[oABSERR]
            IROFF1 = 0
            IROFF2 = 0
            _r2 = range(3, LIMIT + 1)
            for LAST_[oLAST] in _r2:
                _p3 = 0
                while True:
                    if _p3 == 0:
                        A1 = ALIST_[oALIST+MAXERR_[0]]
                        B1 = 0.5*(ALIST_[oALIST+MAXERR_[0]] + BLIST_[oBLIST+MAXERR_[0]])
                        A2 = B1
                        B2 = BLIST_[oBLIST+MAXERR_[0]]
                        dqc25s(_F, _A, _B, ([A1], 0), ([B1], 0), _ALFA, _BETA, (RI, 0), (RJ, 0), (RG, 0), (RH, 0), (AREA1_, 0), (ERROR1_, 0), (RESAS1_, 0), _INTEGR, (NEV_, 0))
                        NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + NEV_[0]
                        dqc25s(_F, _A, _B, ([A2], 0), ([B2], 0), _ALFA, _BETA, (RI, 0), (RJ, 0), (RG, 0), (RH, 0), (AREA2_, 0), (ERROR2_, 0), (RESAS2_, 0), _INTEGR, (NEV_, 0))
                        NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + NEV_[0]
                        AREA12 = AREA1_[0] + AREA2_[0]
                        ERRO12 = ERROR1_[0] + ERROR2_[0]
                        ERRSUM = ERRSUM + ERRO12 - ERRMAX_[0]
                        AREA = AREA + AREA12 - RLIST_[oRLIST+MAXERR_[0]]
                        if not (A_[oA] == A1 or B_[oB] == B2):
                            if RESAS1_[0] == ERROR1_[0] or RESAS2_[0] == ERROR2_[0]:
                                _p3 = 30
                                continue
                            if abs(RLIST_[oRLIST+MAXERR_[0]] - AREA12) < 1e-05*abs(AREA12) and ERRO12 >= 0.99*ERRMAX_[0]:
                                IROFF1 = IROFF1 + 1
                            if LAST_[oLAST] > 10 and ERRO12 > ERRMAX_[0]:
                                IROFF2 = IROFF2 + 1
                        _p3 = 30
                    if _p3 == 30:
                        RLIST_[oRLIST+MAXERR_[0]] = AREA1_[0]
                        RLIST_[oRLIST+LAST_[oLAST]] = AREA2_[0]
                        ERRBND = max(EPSABS, EPSREL*abs(AREA))
                        if not ERRSUM <= ERRBND:
                            if LAST_[oLAST] == LIMIT:
                                IER_[oIER] = 1
                            if IROFF1 >= 6 or IROFF2 >= 20:
                                IER_[oIER] = 2
                            if max(abs(A1), abs(B2)) <= (1.0 + 100.0*EPMACH)*(abs(A2) + 1000.0*UFLOW):
                                IER_[oIER] = 3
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
                        if IER_[oIER] != 0 or ERRSUM <= ERRBND:
                            _p1 = 70
                            _j = 70
                            break
                    break
                if _j: break
            else: LAST_[oLAST] = _r2.start + len(_r2)*_r2.step
            if _j:
                _j = 0; continue
            _p1 = 70
        if _p1 == 70:
            RESULT_[oRESULT] = 0.0
            for K in range(1, LAST_[oLAST] + 1):
                RESULT_[oRESULT] = RESULT_[oRESULT] + RLIST_[oRLIST+K]
            ABSERR_[oABSERR] = ERRSUM
            return
        break
