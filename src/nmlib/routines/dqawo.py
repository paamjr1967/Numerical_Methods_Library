from .._rt import _idiv
from .dqawoe import dqawoe
from .xermsg import xermsg

def dqawo(_F, _A, _B, _OMEGA, _INTEGR, _EPSABS, _EPSREL, _RESULT, _ABSERR, _NEVAL, _IER, _LENIW, _MAXP1, _LENW, _LAST, _IWORK, _WORK):
    """Calculate an approximation to a given definite integral I= Integral of F(X)*W(X) over (A,B), where W(X) = COS(OMEGA*X) or  W(X) = SIN(OMEGA*X), hopefully satisfying the following claim for accuracy ABS(I-RESULT).LE.MAX(EPSABS,EPSREL*ABS(I))."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    OMEGA = _OMEGA[0][_OMEGA[1]]
    INTEGR_, oINTEGR = _INTEGR
    EPSABS = _EPSABS[0][_EPSABS[1]]
    EPSREL = _EPSREL[0][_EPSREL[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LENIW = _LENIW[0][_LENIW[1]]
    MAXP1 = _MAXP1[0][_MAXP1[1]]
    LENW = _LENW[0][_LENW[1]]
    LAST_, oLAST = _LAST
    MOMCOM_ = [0]
    LIMIT = LVL = L1 = L2 = L3 = L4 = 0
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IER_[oIER] = 6
    NEVAL_[oNEVAL] = 0
    LAST_[oLAST] = 0
    RESULT_[oRESULT] = 0.0
    ABSERR_[oABSERR] = 0.0
    if not (LENIW < 2 or MAXP1 < 1 or LENW < LENIW*2 + MAXP1*25):
        LIMIT = _idiv(LENIW, 2)
        L1 = LIMIT + 1
        L2 = LIMIT + L1
        L3 = LIMIT + L2
        L4 = LIMIT + L3
        dqawoe(_F, _A, _B, _OMEGA, _INTEGR, _EPSABS, _EPSREL, ([LIMIT], 0), ([1], 0), _MAXP1, _RESULT, _ABSERR, _NEVAL, _IER, _LAST, (WORK_, oWORK+1), (WORK_, oWORK+L1), (WORK_, oWORK+L2), (WORK_, oWORK+L3), (IWORK_, oIWORK+1), (IWORK_, oIWORK+L1), (MOMCOM_, 0), (WORK_, oWORK+L4))
        LVL = 0
    if IER_[oIER] == 6:
        LVL = 0
    if IER_[oIER] != 0:
        xermsg((['SLATEC'], 0), (['DQAWO'], 0), (['ABNORMAL RETURN'], 0), _IER, ([LVL], 0))
    return
