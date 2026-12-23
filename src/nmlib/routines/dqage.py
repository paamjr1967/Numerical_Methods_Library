from .d1mach import d1mach
from .dqk15 import dqk15
from .dqk21 import dqk21
from .dqk31 import dqk31
from .dqk41 import dqk41
from .dqk51 import dqk51
from .dqk61 import dqk61
from .dqpsrt import dqpsrt

def dqage(_F, _A, _B, _EPSABS, _EPSREL, _KEY, _LIMIT, _RESULT, _ABSERR, _NEVAL, _IER, _ALIST, _BLIST, _RLIST, _ELIST, _IORD, _LAST):
    """The routine calculates an approximation result to a given definite integral   I = Integral of F over (A,B), hopefully satisfying following claim for accuracy ABS(I-RESLT).LE.MAX(EPSABS,EPSREL*ABS(I))."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    EPSABS = _EPSABS[0][_EPSABS[1]]
    EPSREL = _EPSREL[0][_EPSREL[1]]
    KEY = _KEY[0][_KEY[1]]
    LIMIT = _LIMIT[0][_LIMIT[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LAST_, oLAST = _LAST
    AREA1_ = [0.0]
    AREA2_ = [0.0]
    DEFABS_ = [0.0]
    DEFAB1_ = [0.0]
    DEFAB2_ = [0.0]
    ERRMAX_ = [0.0]
    ERROR1_ = [0.0]
    ERROR2_ = [0.0]
    RESABS_ = [0.0]
    MAXERR_ = [0]
    NRMAX_ = [0]
    AREA = AREA12 = A1 = A2 = B1 = B2 = EPMACH = ERRBND = ERRO12 = ERRSUM = UFLOW = 0.0
    IROFF1 = IROFF2 = K = KEYF = 0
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
    _j = 0
    EPMACH = d1mach(([4], 0))
    UFLOW = d1mach(([1], 0))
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
    if EPSABS <= 0.0 and EPSREL < max(50.0*EPMACH, 5e-29):
        IER_[oIER] = 6
    if IER_[oIER] == 6:
        return
    KEYF = KEY
    if KEY <= 0:
        KEYF = 1
    if KEY >= 7:
        KEYF = 6
    NEVAL_[oNEVAL] = 0
    if KEYF == 1:
        dqk15(_F, _A, _B, _RESULT, _ABSERR, (DEFABS_, 0), (RESABS_, 0))
    if KEYF == 2:
        dqk21(_F, _A, _B, _RESULT, _ABSERR, (DEFABS_, 0), (RESABS_, 0))
    if KEYF == 3:
        dqk31(_F, _A, _B, _RESULT, _ABSERR, (DEFABS_, 0), (RESABS_, 0))
    if KEYF == 4:
        dqk41(_F, _A, _B, _RESULT, _ABSERR, (DEFABS_, 0), (RESABS_, 0))
    if KEYF == 5:
        dqk51(_F, _A, _B, _RESULT, _ABSERR, (DEFABS_, 0), (RESABS_, 0))
    if KEYF == 6:
        dqk61(_F, _A, _B, _RESULT, _ABSERR, (DEFABS_, 0), (RESABS_, 0))
    LAST_[oLAST] = 1
    RLIST_[oRLIST+1] = RESULT_[oRESULT]
    ELIST_[oELIST+1] = ABSERR_[oABSERR]
    IORD_[oIORD+1] = 1
    ERRBND = max(EPSABS, EPSREL*abs(RESULT_[oRESULT]))
    if ABSERR_[oABSERR] <= 50.0*EPMACH*DEFABS_[0] and ABSERR_[oABSERR] > ERRBND:
        IER_[oIER] = 2
    if LIMIT == 1:
        IER_[oIER] = 1
    if not (IER_[oIER] != 0 or ABSERR_[oABSERR] <= ERRBND and ABSERR_[oABSERR] != RESABS_[0] or ABSERR_[oABSERR] == 0.0):
        _p1 = 0
        while True:
            if _p1 == 0:
                ERRMAX_[0] = ABSERR_[oABSERR]
                MAXERR_[0] = 1
                AREA = RESULT_[oRESULT]
                ERRSUM = ABSERR_[oABSERR]
                NRMAX_[0] = 1
                IROFF1 = 0
                IROFF2 = 0
                _r2 = range(2, LIMIT + 1)
                for LAST_[oLAST] in _r2:
                    A1 = ALIST_[oALIST+MAXERR_[0]]
                    B1 = 0.5*(ALIST_[oALIST+MAXERR_[0]] + BLIST_[oBLIST+MAXERR_[0]])
                    A2 = B1
                    B2 = BLIST_[oBLIST+MAXERR_[0]]
                    if KEYF == 1:
                        dqk15(_F, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (RESABS_, 0), (DEFAB1_, 0))
                    if KEYF == 2:
                        dqk21(_F, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (RESABS_, 0), (DEFAB1_, 0))
                    if KEYF == 3:
                        dqk31(_F, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (RESABS_, 0), (DEFAB1_, 0))
                    if KEYF == 4:
                        dqk41(_F, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (RESABS_, 0), (DEFAB1_, 0))
                    if KEYF == 5:
                        dqk51(_F, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (RESABS_, 0), (DEFAB1_, 0))
                    if KEYF == 6:
                        dqk61(_F, ([A1], 0), ([B1], 0), (AREA1_, 0), (ERROR1_, 0), (RESABS_, 0), (DEFAB1_, 0))
                    if KEYF == 1:
                        dqk15(_F, ([A2], 0), ([B2], 0), (AREA2_, 0), (ERROR2_, 0), (RESABS_, 0), (DEFAB2_, 0))
                    if KEYF == 2:
                        dqk21(_F, ([A2], 0), ([B2], 0), (AREA2_, 0), (ERROR2_, 0), (RESABS_, 0), (DEFAB2_, 0))
                    if KEYF == 3:
                        dqk31(_F, ([A2], 0), ([B2], 0), (AREA2_, 0), (ERROR2_, 0), (RESABS_, 0), (DEFAB2_, 0))
                    if KEYF == 4:
                        dqk41(_F, ([A2], 0), ([B2], 0), (AREA2_, 0), (ERROR2_, 0), (RESABS_, 0), (DEFAB2_, 0))
                    if KEYF == 5:
                        dqk51(_F, ([A2], 0), ([B2], 0), (AREA2_, 0), (ERROR2_, 0), (RESABS_, 0), (DEFAB2_, 0))
                    if KEYF == 6:
                        dqk61(_F, ([A2], 0), ([B2], 0), (AREA2_, 0), (ERROR2_, 0), (RESABS_, 0), (DEFAB2_, 0))
                    NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + 1
                    AREA12 = AREA1_[0] + AREA2_[0]
                    ERRO12 = ERROR1_[0] + ERROR2_[0]
                    ERRSUM = ERRSUM + ERRO12 - ERRMAX_[0]
                    AREA = AREA + AREA12 - RLIST_[oRLIST+MAXERR_[0]]
                    if not (DEFAB1_[0] == ERROR1_[0] or DEFAB2_[0] == ERROR2_[0]):
                        if abs(RLIST_[oRLIST+MAXERR_[0]] - AREA12) <= 1e-05*abs(AREA12) and ERRO12 >= 0.99*ERRMAX_[0]:
                            IROFF1 = IROFF1 + 1
                        if LAST_[oLAST] > 10 and ERRO12 > ERRMAX_[0]:
                            IROFF2 = IROFF2 + 1
                    RLIST_[oRLIST+MAXERR_[0]] = AREA1_[0]
                    RLIST_[oRLIST+LAST_[oLAST]] = AREA2_[0]
                    ERRBND = max(EPSABS, EPSREL*abs(AREA))
                    if not ERRSUM <= ERRBND:
                        if IROFF1 >= 6 or IROFF2 >= 20:
                            IER_[oIER] = 2
                        if LAST_[oLAST] == LIMIT:
                            IER_[oIER] = 1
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
                        _p1 = 40
                        _j = 40
                        break
                else: LAST_[oLAST] = _r2.start + len(_r2)*_r2.step
                if _j:
                    _j = 0; continue
                _p1 = 40
            if _p1 == 40:
                RESULT_[oRESULT] = 0.0
                for K in range(1, LAST_[oLAST] + 1):
                    RESULT_[oRESULT] = RESULT_[oRESULT] + RLIST_[oRLIST+K]
                ABSERR_[oABSERR] = ERRSUM
            break
    if KEYF != 1:
        NEVAL_[oNEVAL] = (10*KEYF + 1)*(2*NEVAL_[oNEVAL] + 1)
    if KEYF == 1:
        NEVAL_[oNEVAL] = 30*NEVAL_[oNEVAL] + 15
    return
