from .._rt import _idiv
from .dqawfe import dqawfe
from .xermsg import xermsg

def dqawf(_F, _A, _OMEGA, _INTEGR, _EPSABS, _RESULT, _ABSERR, _NEVAL, _IER, _LIMLST, _LST, _LENIW, _MAXP1, _LENW, _IWORK, _WORK):
    """The routine calculates an approximation result to a given Fourier integral I=Integral of F(X)*W(X) over (A,INFINITY) where W(X) = COS(OMEGA*X) or W(X) = SIN(OMEGA*X). Hopefully satisfying following claim for accuracy ABS(I-RESULT).LE.EPSABS."""
    A = _A[0][_A[1]]
    OMEGA = _OMEGA[0][_OMEGA[1]]
    INTEGR_, oINTEGR = _INTEGR
    EPSABS = _EPSABS[0][_EPSABS[1]]
    RESULT_, oRESULT = _RESULT
    ABSERR_, oABSERR = _ABSERR
    NEVAL_, oNEVAL = _NEVAL
    IER_, oIER = _IER
    LIMLST = _LIMLST[0][_LIMLST[1]]
    LST_, oLST = _LST
    LENIW = _LENIW[0][_LENIW[1]]
    MAXP1 = _MAXP1[0][_MAXP1[1]]
    LENW = _LENW[0][_LENW[1]]
    LIMIT = LL2 = LVL = L1 = L2 = L3 = L4 = L5 = L6 = 0
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IER_[oIER] = 6
    NEVAL_[oNEVAL] = 0
    RESULT_[oRESULT] = 0.0
    ABSERR_[oABSERR] = 0.0
    if not (LIMLST < 3 or LENIW < LIMLST + 2 or MAXP1 < 1 or LENW < LENIW*2 + MAXP1*25):
        LIMIT = _idiv(LENIW - LIMLST, 2)
        L1 = LIMLST + 1
        L2 = LIMLST + L1
        L3 = LIMIT + L2
        L4 = LIMIT + L3
        L5 = LIMIT + L4
        L6 = LIMIT + L5
        LL2 = LIMIT + L1
        dqawfe(_F, _A, _OMEGA, _INTEGR, _EPSABS, _LIMLST, ([LIMIT], 0), _MAXP1, _RESULT, _ABSERR, _NEVAL, _IER, (WORK_, oWORK+1), (WORK_, oWORK+L1), (IWORK_, oIWORK+1), _LST, (WORK_, oWORK+L2), (WORK_, oWORK+L3), (WORK_, oWORK+L4), (WORK_, oWORK+L5), (IWORK_, oIWORK+L1), (IWORK_, oIWORK+LL2), (WORK_, oWORK+L6))
        LVL = 0
    if IER_[oIER] == 6:
        LVL = 1
    if IER_[oIER] != 0:
        xermsg((['SLATEC'], 0), (['DQAWF'], 0), (['ABNORMAL RETURN'], 0), _IER, ([LVL], 0))
    return
