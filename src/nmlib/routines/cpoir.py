from .._rt import _io, _pad, log10
from .ccopy import ccopy
from .cpofa import cpofa
from .cposl import cposl
from .dcdot import dcdot
from .r1mach import r1mach
from .scasum import scasum
from .xermsg import xermsg

def cpoir(_A, _LDA, _N, _V, _ITASK, _IND, _WORK):
    """Solve a positive definite Hermitian system of linear equations.  Iterative refinement is used to obtain an error estimate."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    ITASK = _ITASK[0][_ITASK[1]]
    IND_, oIND = _IND
    INFO_ = [0]
    DR1_ = [0.0]
    DI1_ = [0.0]
    DR2_ = [0.0]
    DI2_ = [0.0]
    J = 0
    XNORM = DNORM = 0.0
    XERN1 = XERN2 = '        '
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    V_, oV_ = _V
    oV = oV_ - 1
    WORK_, oWORK_ = _WORK
    s1WORK = N
    oWORK = oWORK_ - s1WORK - 1
    if LDA < N:
        IND_[oIND] = -1
        XERN1 = _pad(_io.sformat('(I8)', [LDA]), 8)
        XERN2 = _pad(_io.sformat('(I8)', [N]), 8)
        xermsg((['SLATEC'], 0), (['CPOIR'], 0), (['LDA = ' + XERN1 + ' IS LESS THAN N = ' + XERN2], 0), ([-1], 0), ([1], 0))
        return
    if N <= 0:
        IND_[oIND] = -2
        XERN1 = _pad(_io.sformat('(I8)', [N]), 8)
        xermsg((['SLATEC'], 0), (['CPOIR'], 0), (['N = ' + XERN1 + ' IS LESS THAN 1'], 0), ([-2], 0), ([1], 0))
        return
    if ITASK < 1:
        IND_[oIND] = -3
        XERN1 = _pad(_io.sformat('(I8)', [ITASK]), 8)
        xermsg((['SLATEC'], 0), (['CPOIR'], 0), (['ITASK = ' + XERN1 + ' IS LESS THAN 1'], 0), ([-3], 0), ([1], 0))
        return
    if ITASK == 1:
        for J in range(1, N + 1):
            ccopy(_N, (A_, oA+J*s1A+1), ([1], 0), (WORK_, oWORK+J*s1WORK+1), ([1], 0))
        cpofa(_WORK, _N, _N, (INFO_, 0))
        if INFO_[0] != 0:
            IND_[oIND] = -4
            xermsg((['SLATEC'], 0), (['CPOIR'], 0), (['SINGULAR OR NOT POSITIVE DEFINITE - NO SOLUTION'], 0), ([-4], 0), ([1], 0))
            return
    ccopy(_N, (V_, oV+1), ([1], 0), (WORK_, oWORK+(N + 1)*s1WORK+1), ([1], 0))
    cposl(_WORK, _N, _N, _V)
    XNORM = scasum(_N, (V_, oV+1), ([1], 0))
    if XNORM == 0.0:
        IND_[oIND] = 75
        return
    for J in range(1, N + 1):
        dcdot(([J - 1], 0), ([-1.0], 0), (A_, oA+J*s1A+1), ([1], 0), (V_, oV+1), ([1], 0), (DR1_, 0), (DI1_, 0))
        dcdot(([N - J + 1], 0), ([1.0], 0), (A_, oA+J+J*s1A), _LDA, (V_, oV+J), ([1], 0), (DR2_, 0), (DI2_, 0))
        DR1_[0] = DR1_[0] + DR2_[0] - WORK_[oWORK+J+(N + 1)*s1WORK].real
        DI1_[0] = DI1_[0] + DI2_[0] - WORK_[oWORK+J+(N + 1)*s1WORK].imag
        WORK_[oWORK+J+(N + 1)*s1WORK] = complex(DR1_[0], DI1_[0])
    cposl(_WORK, _N, _N, (WORK_, oWORK+(N + 1)*s1WORK+1))
    DNORM = scasum(_N, (WORK_, oWORK+(N + 1)*s1WORK+1), ([1], 0))
    IND_[oIND] = int(-log10(max(r1mach(([4], 0)), DNORM/XNORM)))
    if IND_[oIND] <= 0:
        IND_[oIND] = -10
        xermsg((['SLATEC'], 0), (['CPOIR'], 0), (['SOLUTION MAY HAVE NO SIGNIFICANCE'], 0), ([-10], 0), ([0], 0))
    return
