from .._rt import _io, _pad
from .dwnlsm import dwnlsm
from .xermsg import xermsg

def dwnnls(_W, _MDW, _ME, _MA, _N, _L, _PRGOPT, _X, _RNORM, _MODE, _IWORK, _WORK):
    """Solve a linearly constrained least squares problem with equality constraints and nonnegativity constraints on selected variables."""
    MDW = _MDW[0][_MDW[1]]
    ME = _ME[0][_ME[1]]
    MA = _MA[0][_MA[1]]
    N = _N[0][_N[1]]
    L = _L[0][_L[1]]
    RNORM_, oRNORM = _RNORM
    MODE_, oMODE = _MODE
    L1 = L2 = L3 = L4 = L5 = LIW = LW = 0
    XERN1 = '        '
    W_, oW_ = _W
    s1W = MDW
    oW = oW_ - s1W - 1
    PRGOPT_, oPRGOPT_ = _PRGOPT
    oPRGOPT = oPRGOPT_ - 1
    X_, oX_ = _X
    oX = oX_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    MODE_[oMODE] = 0
    if MA + ME <= 0 or N <= 0:
        return
    if IWORK_[oIWORK+1] > 0:
        LW = ME + MA + 5*N
        if IWORK_[oIWORK+1] < LW:
            XERN1 = _pad(_io.sformat('(I8)', [LW]), 8)
            xermsg((['SLATEC'], 0), (['DWNNLS'], 0), (['INSUFFICIENT STORAGE ' + 'ALLOCATED FOR WORK(*), NEED LW = ' + XERN1], 0), ([2], 0), ([1], 0))
            MODE_[oMODE] = 2
            return
    if IWORK_[oIWORK+2] > 0:
        LIW = ME + MA + N
        if IWORK_[oIWORK+2] < LIW:
            XERN1 = _pad(_io.sformat('(I8)', [LIW]), 8)
            xermsg((['SLATEC'], 0), (['DWNNLS'], 0), (['INSUFFICIENT STORAGE ' + 'ALLOCATED FOR IWORK(*), NEED LIW = ' + XERN1], 0), ([2], 0), ([1], 0))
            MODE_[oMODE] = 2
            return
    if MDW < ME + MA:
        xermsg((['SLATEC'], 0), (['DWNNLS'], 0), (['THE VALUE MDW.LT.ME+MA IS AN ERROR'], 0), ([1], 0), ([1], 0))
        MODE_[oMODE] = 2
        return
    if L < 0 or L > N:
        xermsg((['SLATEC'], 0), (['DWNNLS'], 0), (['L.GE.0 .AND. L.LE.N IS REQUIRED'], 0), ([2], 0), ([1], 0))
        MODE_[oMODE] = 2
        return
    L1 = N + 1
    L2 = L1 + N
    L3 = L2 + ME + MA
    L4 = L3 + N
    L5 = L4 + N
    dwnlsm(_W, _MDW, _ME, _MA, _N, _L, _PRGOPT, _X, _RNORM, _MODE, _IWORK, (IWORK_, oIWORK+L1), (WORK_, oWORK+1), (WORK_, oWORK+L1), (WORK_, oWORK+L2), (WORK_, oWORK+L3), (WORK_, oWORK+L4), (WORK_, oWORK+L5))
    return
