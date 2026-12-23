from .d1mach import d1mach
from .dqc25c import dqc25c
from .dqpsrt import dqpsrt

def dqawce(_F, _A, _B, _C, _EPSABS, _EPSREL, _LIMIT, _RESULT, _ABSERR, _NEVAL, _IER, _ALIST, _BLIST, _RLIST, _ELIST, _IORD, _LAST):
    """The routine calculates an approximation result to a CAUCHY PRINCIPAL VALUE I = Integral of F*W over (A,B) (W(X) = 1/(X-C), (C.NE.A, C.NE.B), hopefully satisfying following claim for accuracy ABS(I-RESULT).LE.MAX(EPSABS,EPSREL*ABS(I))"""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    C_, oC = _C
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
    KRULE_ = [0]
    MAXERR_ = [0]
    NEV_ = [0]
    NRMAX_ = [0]
    AA = AREA = AREA12 = A1 = A2 = BB = B1 = B2 = EPMACH = ERRBND = ERRO12 = ERRSUM = 0.0
    UFLOW = 0.0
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
    _j = 0
    EPMACH = d1mach(([4], 0))
    UFLOW = d1mach(([1], 0))
    IER_[oIER] = 6
    NEVAL_[oNEVAL] = 0
    LAST_[oLAST] = 0
    ALIST_[oALIST+1] = A
    BLIST_[oBLIST+1] = B
    RLIST_[oRLIST+1] = 0.0
    ELIST_[oELIST+1] = 0.0
    IORD_[oIORD+1] = 0
    RESULT_[oRESULT] = 0.0
    ABSERR_[oABSERR] = 0.0
    if C_[oC] == A or C_[oC] == B or EPSABS <= 0.0 and EPSREL < max(50.0*EPMACH, 5e-29):
        return
    AA = A
    BB = B
    if not A <= B:
        AA = B
        BB = A
    IER_[oIER] = 0
    KRULE_[0] = 1
    dqc25c(_F, ([AA], 0), ([BB], 0), _C, _RESULT, _ABSERR, (KRULE_, 0), _NEVAL)
    LAST_[oLAST] = 1
    RLIST_[oRLIST+1] = RESULT_[oRESULT]
    ELIST_[oELIST+1] = ABSERR_[oABSERR]
    IORD_[oIORD+1] = 1
    ALIST_[oALIST+1] = A
    BLIST_[oBLIST+1] = B
    ERRBND = max(EPSABS, EPSREL*abs(RESULT_[oRESULT]))
    if LIMIT == 1:
        IER_[oIER] = 1
    if not (ABSERR_[oABSERR] < min(0.01*abs(RESULT_[oRESULT]), ERRBND) or IER_[oIER] == 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                ALIST_[oALIST+1] = AA
                BLIST_[oBLIST+1] = BB
                RLIST_[oRLIST+1] = RESULT_[oRESULT]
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
                    B2 = BLIST_[oBLIST+MAXERR_[0]]
                    if C_[oC] <= B1 and C_[oC] > A1:
                        B1 = 0.5*(C_[oC] + B2)
                    if C_[oC] > B1 and C_[oC] < B2:
                        B1 = 0.5*(A1 + C_[oC])
                    A2 = B1
                    KRULE_[0] = 2
                    dqc25c(_F, ([A1], 0), ([B1], 0), _C, (AREA1_, 0), (ERROR1_, 0), (KRULE_, 0), (NEV_, 0))
                    NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + NEV_[0]
                    dqc25c(_F, ([A2], 0), ([B2], 0), _C, (AREA2_, 0), (ERROR2_, 0), (KRULE_, 0), (NEV_, 0))
                    NEVAL_[oNEVAL] = NEVAL_[oNEVAL] + NEV_[0]
                    AREA12 = AREA1_[0] + AREA2_[0]
                    ERRO12 = ERROR1_[0] + ERROR2_[0]
                    ERRSUM = ERRSUM + ERRO12 - ERRMAX_[0]
                    AREA = AREA + AREA12 - RLIST_[oRLIST+MAXERR_[0]]
                    if abs(RLIST_[oRLIST+MAXERR_[0]] - AREA12) < 1e-05*abs(AREA12) and ERRO12 >= 0.99*ERRMAX_[0] and KRULE_[0] == 0:
                        IROFF1 = IROFF1 + 1
                    if LAST_[oLAST] > 10 and ERRO12 > ERRMAX_[0] and KRULE_[0] == 0:
                        IROFF2 = IROFF2 + 1
                    RLIST_[oRLIST+MAXERR_[0]] = AREA1_[0]
                    RLIST_[oRLIST+LAST_[oLAST]] = AREA2_[0]
                    ERRBND = max(EPSABS, EPSREL*abs(AREA))
                    if not ERRSUM <= ERRBND:
                        if IROFF1 >= 6 and IROFF2 > 20:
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
                        _p1 = 50
                        _j = 50
                        break
                else: LAST_[oLAST] = _r2.start + len(_r2)*_r2.step
                if _j:
                    _j = 0; continue
                _p1 = 50
            if _p1 == 50:
                RESULT_[oRESULT] = 0.0
                for K in range(1, LAST_[oLAST] + 1):
                    RESULT_[oRESULT] = RESULT_[oRESULT] + RLIST_[oRLIST+K]
                ABSERR_[oABSERR] = ERRSUM
            break
    if AA == B:
        RESULT_[oRESULT] = -RESULT_[oRESULT]
    return
