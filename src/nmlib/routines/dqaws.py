from .dqawse import dqawse
from .xermsg import xermsg

def dqaws(_F, _A, _B, _ALFA, _BETA, _INTEGR, _EPSABS, _EPSREL, _RESULT, _ABSERR, _NEVAL, _IER, _LIMIT, _LENW, _LAST, _IWORK, _WORK):
    """The routine calculates an approximation result to a given definite integral I = Integral of F*W over (A,B), (where W shows a singular behaviour at the end points see parameter INTEGR). Hopefully satisfying following claim for accuracy ABS(I-RESULT).LE.MAX(EPSABS,EPSREL*ABS(I))."""
    A_, oA = _A
    B_, oB = _B
    ALFA_, oALFA = _ALFA
    BETA_, oBETA = _BETA
    INTEGR_, oINTEGR = _INTEGR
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
    if not (LIMIT < 2 or LENW < LIMIT*4):
        L1 = LIMIT + 1
        L2 = LIMIT + L1
        L3 = LIMIT + L2
        dqawse(_F, _A, _B, _ALFA, _BETA, _INTEGR, _EPSABS, _EPSREL, _LIMIT, _RESULT, _ABSERR, _NEVAL, _IER, (WORK_, oWORK+1), (WORK_, oWORK+L1), (WORK_, oWORK+L2), (WORK_, oWORK+L3), _IWORK, _LAST)
        LVL = 0
    if IER_[oIER] == 6:
        LVL = 1
    if IER_[oIER] != 0:
        xermsg((['SLATEC'], 0), (['DQAWS'], 0), (['ABNORMAL RETURN'], 0), _IER, ([LVL], 0))
    return
