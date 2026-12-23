from .._rt import _io, _pad, log10
from .ccopy import ccopy
from .cdcdot import cdcdot
from .cnbfa import cnbfa
from .cnbsl import cnbsl
from .r1mach import r1mach
from .scasum import scasum
from .xermsg import xermsg

def cnbir(_ABE, _LDA, _N, _ML, _MU, _V, _ITASK, _IND, _WORK, _IWORK):
    """Solve a general nonsymmetric banded system of linear equations.  Iterative refinement is used to obtain an error estimate."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ML = _ML[0][_ML[1]]
    MU = _MU[0][_MU[1]]
    ITASK = _ITASK[0][_ITASK[1]]
    IND_, oIND = _IND
    INFO_ = [0]
    J = K = KK = L = M = NC = 0
    XNORM = DNORM = 0.0
    XERN1 = XERN2 = '        '
    ABE_, oABE_ = _ABE
    s1ABE = LDA
    oABE = oABE_ - s1ABE - 1
    V_, oV_ = _V
    oV = oV_ - 1
    WORK_, oWORK_ = _WORK
    s1WORK = N
    oWORK = oWORK_ - s1WORK - 1
    IWORK_, oIWORK_ = _IWORK
    oIWORK = oIWORK_ - 1
    if LDA < N:
        IND_[oIND] = -1
        XERN1 = _pad(_io.sformat('(I8)', [LDA]), 8)
        XERN2 = _pad(_io.sformat('(I8)', [N]), 8)
        xermsg((['SLATEC'], 0), (['CNBIR'], 0), (['LDA = ' + XERN1 + ' IS LESS THAN N = ' + XERN2], 0), ([-1], 0), ([1], 0))
        return
    if N <= 0:
        IND_[oIND] = -2
        XERN1 = _pad(_io.sformat('(I8)', [N]), 8)
        xermsg((['SLATEC'], 0), (['CNBIR'], 0), (['N = ' + XERN1 + ' IS LESS THAN 1'], 0), ([-2], 0), ([1], 0))
        return
    if ITASK < 1:
        IND_[oIND] = -3
        XERN1 = _pad(_io.sformat('(I8)', [ITASK]), 8)
        xermsg((['SLATEC'], 0), (['CNBIR'], 0), (['ITASK = ' + XERN1 + ' IS LESS THAN 1'], 0), ([-3], 0), ([1], 0))
        return
    if ML < 0 or ML >= N:
        IND_[oIND] = -5
        XERN1 = _pad(_io.sformat('(I8)', [ML]), 8)
        xermsg((['SLATEC'], 0), (['CNBIR'], 0), (['ML = ' + XERN1 + ' IS OUT OF RANGE'], 0), ([-5], 0), ([1], 0))
        return
    if MU < 0 or MU >= N:
        IND_[oIND] = -6
        XERN1 = _pad(_io.sformat('(I8)', [MU]), 8)
        xermsg((['SLATEC'], 0), (['CNBIR'], 0), (['MU = ' + XERN1 + ' IS OUT OF RANGE'], 0), ([-6], 0), ([1], 0))
        return
    NC = 2*ML + MU + 1
    if ITASK == 1:
        M = ML + MU + 1
        for J in range(1, M + 1):
            ccopy(_N, (ABE_, oABE+J*s1ABE+1), ([1], 0), (WORK_, oWORK+J*s1WORK+1), ([1], 0))
        cnbfa(_WORK, _N, _N, _ML, _MU, _IWORK, (INFO_, 0))
        if INFO_[0] != 0:
            IND_[oIND] = -4
            xermsg((['SLATEC'], 0), (['CNBIR'], 0), (['SINGULAR MATRIX A - NO SOLUTION'], 0), ([-4], 0), ([1], 0))
            return
    ccopy(_N, (V_, oV+1), ([1], 0), (WORK_, oWORK+(NC + 1)*s1WORK+1), ([1], 0))
    cnbsl(_WORK, _N, _N, _ML, _MU, _IWORK, _V, ([0], 0))
    XNORM = scasum(_N, (V_, oV+1), ([1], 0))
    if XNORM == 0.0:
        IND_[oIND] = 75
        return
    for J in range(1, N + 1):
        K = max(1, ML + 2 - J)
        KK = max(1, J - ML)
        L = min(J - 1, ML) + min(N - J, MU) + 1
        WORK_[oWORK+J+(NC + 1)*s1WORK] = cdcdot(([L], 0), ([-WORK_[oWORK+J+(NC + 1)*s1WORK]], 0), (ABE_, oABE+J+K*s1ABE), _LDA, (V_, oV+KK), ([1], 0))
    cnbsl(_WORK, _N, _N, _ML, _MU, _IWORK, (WORK_, oWORK+(NC + 1)*s1WORK+1), ([0], 0))
    DNORM = scasum(_N, (WORK_, oWORK+(NC + 1)*s1WORK+1), ([1], 0))
    IND_[oIND] = int(-log10(max(r1mach(([4], 0)), DNORM/XNORM)))
    if IND_[oIND] <= 0:
        IND_[oIND] = -10
        xermsg((['SLATEC'], 0), (['CNBIR'], 0), (['SOLUTION MAY HAVE NO SIGNIFICANCE'], 0), ([-10], 0), ([0], 0))
    return
