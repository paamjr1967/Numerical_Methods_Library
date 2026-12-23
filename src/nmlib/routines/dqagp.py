from .._rt import _idiv
from .dqagpe import dqagpe
from .xermsg import xermsg

def dqagp(_F, _A, _B, _NPTS2, _POINTS, _EPSABS, _EPSREL, _RESULT, _ABSERR, _NEVAL, _IER, _LENIW, _LENW, _LAST, _IWORK, _WORK):
    """The routine calculates an approximation result to a given definite integral I = Integral of F over (A,B), hopefully satisfying following claim for accuracy break points of the integration interval, where local difficulties of the integrand may occur (e.g. SINGULARITIES, DISCONTINUITIES), are provided by the user."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    NPTS2 = _NPTS2[0][_NPTS2[1]]
    EPSABS = _EPSABS[0][_EPSABS[1]]
    EPSREL = _EPSREL[0][_EPSREL[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LENIW = _LENIW[0][_LENIW[1]]
    LENW = _LENW[0][_LENW[1]]
    LAST_, oLAST = _LAST
    LIMIT = LVL = L1 = L2 = L3 = L4 = 0
    POINTS_, oPOINTS_ = _POINTS
    oPOINTS = oPOINTS_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IER_[oIER] = 6
    NEVAL_[oNEVAL] = 0
    LAST_[oLAST] = 0
    RESULT_[oRESULT] = 0.0
    ABSERR_[oABSERR] = 0.0
    if not (LENIW < 3*NPTS2 - 2 or LENW < LENIW*2 - NPTS2 or NPTS2 < 2):
        LIMIT = _idiv(LENIW - NPTS2, 2)
        L1 = LIMIT + 1
        L2 = LIMIT + L1
        L3 = LIMIT + L2
        L4 = LIMIT + L3
        dqagpe(_F, _A, _B, _NPTS2, _POINTS, _EPSABS, _EPSREL, ([LIMIT], 0), _RESULT, _ABSERR, _NEVAL, _IER, (WORK_, oWORK+1), (WORK_, oWORK+L1), (WORK_, oWORK+L2), (WORK_, oWORK+L3), (WORK_, oWORK+L4), (IWORK_, oIWORK+1), (IWORK_, oIWORK+L1), (IWORK_, oIWORK+L2), _LAST)
        LVL = 0
    if IER_[oIER] == 6:
        LVL = 1
    if IER_[oIER] != 0:
        xermsg((['SLATEC'], 0), (['DQAGP'], 0), (['ABNORMAL RETURN'], 0), _IER, ([LVL], 0))
    return
