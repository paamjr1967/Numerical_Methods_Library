from .._rt import _io, _pad, log10
from .r1mach import r1mach
from .sgeco import sgeco
from .sgesl import sgesl
from .xermsg import xermsg

def sgefs(_A, _LDA, _N, _V, _ITASK, _IND, _WORK, _IWORK):
    """Solve a general system of linear equations."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ITASK = _ITASK[0][_ITASK[1]]
    IND_, oIND = _IND
    RCOND_ = [0.0]
    XERN1 = XERN2 = '        '
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    V_, oV_ = _V
    oV = oV_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    if LDA < N:
        IND_[oIND] = -1
        XERN1 = _pad(_io.sformat('(I8)', [LDA]), 8)
        XERN2 = _pad(_io.sformat('(I8)', [N]), 8)
        xermsg((['SLATEC'], 0), (['SGEFS'], 0), (['LDA = ' + XERN1 + ' IS LESS THAN N = ' + XERN2], 0), ([-1], 0), ([1], 0))
        return
    if N <= 0:
        IND_[oIND] = -2
        XERN1 = _pad(_io.sformat('(I8)', [N]), 8)
        xermsg((['SLATEC'], 0), (['SGEFS'], 0), (['N = ' + XERN1 + ' IS LESS THAN 1'], 0), ([-2], 0), ([1], 0))
        return
    if ITASK < 1:
        IND_[oIND] = -3
        XERN1 = _pad(_io.sformat('(I8)', [ITASK]), 8)
        xermsg((['SLATEC'], 0), (['SGEFS'], 0), (['ITASK = ' + XERN1 + ' IS LESS THAN 1'], 0), ([-3], 0), ([1], 0))
        return
    if ITASK == 1:
        sgeco(_A, _LDA, _N, _IWORK, (RCOND_, 0), _WORK)
        if RCOND_[0] == 0.0:
            IND_[oIND] = -4
            xermsg((['SLATEC'], 0), (['SGEFS'], 0), (['SINGULAR MATRIX A - NO SOLUTION'], 0), ([-4], 0), ([1], 0))
            return
        IND_[oIND] = int(-log10(r1mach(([4], 0))/RCOND_[0]))
        if IND_[oIND] <= 0:
            IND_[oIND] = -10
            xermsg((['SLATEC'], 0), (['SGEFS'], 0), (['SOLUTION MAY HAVE NO SIGNIFICANCE'], 0), ([-10], 0), ([0], 0))
    sgesl(_A, _LDA, _N, _IWORK, _V, ([0], 0))
    return
