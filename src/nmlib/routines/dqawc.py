from .dqawce import dqawce
from .xermsg import xermsg

def dqawc(_F, _A, _B, _C, _EPSABS, _EPSREL, _RESULT, _ABSERR, _NEVAL, _IER, _LIMIT, _LENW, _LAST, _IWORK, _WORK):
    """The routine calculates an approximation result to a Cauchy principal value I = INTEGRAL of F*W over (A,B) (W(X) = 1/((X-C), C.NE.A, C.NE.B), hopefully satisfying following claim for accuracy ABS(I-RESULT).LE.MAX(EPSABE,EPSREL*ABS(I))."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    C_, oC = _C
    EPSABS = _EPSABS[0][_EPSABS[1]]
    EPSREL = _EPSREL[0][_EPSREL[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LIMIT = _LIMIT[0][_LIMIT[1]]
    LENW = _LENW[0][_LENW[1]]
    LAST_, oLAST = _LAST
    LVL = L1 = L2 = L3 = 0
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IER_[oIER] = 6
    NEVAL_[oNEVAL] = 0
    LAST_[oLAST] = 0
    RESULT_[oRESULT] = 0.0
    ABSERR_[oABSERR] = 0.0
    if not (LIMIT < 1 or LENW < LIMIT*4):
        L1 = LIMIT + 1
        L2 = LIMIT + L1
        L3 = LIMIT + L2
        dqawce(_F, _A, _B, _C, _EPSABS, _EPSREL, _LIMIT, _RESULT, _ABSERR, _NEVAL, _IER, (WORK_, oWORK+1), (WORK_, oWORK+L1), (WORK_, oWORK+L2), (WORK_, oWORK+L3), _IWORK, _LAST)
        LVL = 0
    if IER_[oIER] == 6:
        LVL = 1
    if IER_[oIER] != 0:
        xermsg((['SLATEC'], 0), (['DQAWC'], 0), (['ABNORMAL RETURN'], 0), _IER, ([LVL], 0))
    return
