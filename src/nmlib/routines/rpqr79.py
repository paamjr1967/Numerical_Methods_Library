from .hqr import hqr
from .xermsg import xermsg

def rpqr79(_NDEG, _COEFF, _ROOT, _IERR, _WORK):
    """Find the zeros of a polynomial with real coefficients."""
    NDEG = _NDEG[0][_NDEG[1]]
    IERR_, oIERR = _IERR
    SCALE = 0.0
    K = KH = KWR = KWI = KCOL = KWEND = KM1 = 0
    COEFF_, oCOEFF_ = _COEFF
    oCOEFF = oCOEFF_ - 1
    ROOT_, oROOT_ = _ROOT
    oROOT = oROOT_ - 1
    WORK_, oWORK_ = _WORK
    oWORK = oWORK_ - 1
    IERR_[oIERR] = 0
    if abs(COEFF_[oCOEFF+1]) == 0.0:
        IERR_[oIERR] = 2
        xermsg((['SLATEC'], 0), (['RPQR79'], 0), (['LEADING COEFFICIENT IS ZERO.'], 0), ([2], 0), ([1], 0))
        return
    if NDEG <= 0:
        IERR_[oIERR] = 3
        xermsg((['SLATEC'], 0), (['RPQR79'], 0), (['DEGREE INVALID.'], 0), ([3], 0), ([1], 0))
        return
    if NDEG == 1:
        ROOT_[oROOT+1] = complex(-(COEFF_[oCOEFF+2]/COEFF_[oCOEFF+1]), 0.0)
        return
    SCALE = 1.0/COEFF_[oCOEFF+1]
    KH = 1
    KWR = KH + NDEG*NDEG
    KWI = KWR + NDEG
    KWEND = KWI + NDEG - 1
    for K in range(1, KWEND + 1):
        WORK_[oWORK+K] = 0.0
    for K in range(1, NDEG + 1):
        KCOL = (K - 1)*NDEG + 1
        WORK_[oWORK+KCOL] = -(COEFF_[oCOEFF+K+1]*SCALE)
        if K != NDEG:
            WORK_[oWORK+KCOL + K] = 1.0
    hqr(_NDEG, _NDEG, ([1], 0), _NDEG, (WORK_, oWORK+KH), (WORK_, oWORK+KWR), (WORK_, oWORK+KWI), _IERR)
    if IERR_[oIERR] != 0:
        IERR_[oIERR] = 1
        xermsg((['SLATEC'], 0), (['CPQR79'], 0), (['NO CONVERGENCE IN 30 QR ITERATIONS.'], 0), ([1], 0), ([1], 0))
        return
    for K in range(1, NDEG + 1):
        KM1 = K - 1
        ROOT_[oROOT+K] = complex(WORK_[oWORK+KWR + KM1], WORK_[oWORK+KWI + KM1])
    return
