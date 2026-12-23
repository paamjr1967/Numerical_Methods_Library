from .._rt import _ipow, log
from .chkprm import chkprm
from .spelip import spelip

def sepeli(_INTL, _IORDER, _A, _B, _M, _MBDCND, _BDA, _ALPHA, _BDB, _BETA, _C, _D, _N, _NBDCND, _BDC, _GAMA, _BDD, _XNU, _COFX, _COFY, _GRHS, _USOL, _IDMN, _W, _PERTRB, _IERROR):
    """Discretize and solve a second and, optionally, a fourth order finite difference approximation on a uniform grid to the general separable elliptic partial differential equation on a rectangle with any combination of periodic or mixed boundary conditions."""
    INTL = _INTL[0][_INTL[1]]
    IORDER = _IORDER[0][_IORDER[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    ALPHA = _ALPHA[0][_ALPHA[1]]
    BETA = _BETA[0][_BETA[1]]
    C = _C[0][_C[1]]
    D = _D[0][_D[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    GAMA = _GAMA[0][_GAMA[1]]
    XNU = _XNU[0][_XNU[1]]
    IDMN = _IDMN[0][_IDMN[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERROR_, oIERROR = _IERROR
    L = LOGB2N = LL = K = LENGTH = LINPUT = LOUTPT = I1 = I2 = I3 = I4 = I5 = 0
    I6 = I7 = I8 = I9 = I10 = I11 = I12 = I13 = 0
    BDA_, oBDA_ = _BDA
    oBDA = oBDA_ - 1
    BDB_, oBDB_ = _BDB
    oBDB = oBDB_ - 1
    BDC_, oBDC_ = _BDC
    oBDC = oBDC_ - 1
    BDD_, oBDD_ = _BDD
    oBDD = oBDD_ - 1
    GRHS_, oGRHS_ = _GRHS
    s1GRHS = IDMN
    oGRHS = oGRHS_ - s1GRHS - 1
    USOL_, oUSOL_ = _USOL
    s1USOL = IDMN
    oUSOL = oUSOL_ - s1USOL - 1
    W_, oW_ = _W
    oW = oW_ - 1
    chkprm(_INTL, _IORDER, _A, _B, _M, _MBDCND, _C, _D, _N, _NBDCND, _COFX, _COFY, _IDMN, _IERROR)
    if IERROR_[oIERROR] != 0:
        return
    L = N + 1
    if NBDCND == 0:
        L = N
    LOGB2N = int(log(L + 0.5)/log(2.0)) + 1
    LL = _ipow(2, LOGB2N + 1)
    K = M + 1
    L = N + 1
    LENGTH = (LOGB2N - 2)*LL + LOGB2N + max(2*L, 6*K) + 5
    if NBDCND == 0:
        LENGTH = LENGTH + 2*L
    IERROR_[oIERROR] = 11
    LINPUT = int(W_[oW+1] + 0.5)
    LOUTPT = LENGTH + 6*(K + L) + 1
    W_[oW+1] = float(LOUTPT)
    if LOUTPT > LINPUT:
        return
    IERROR_[oIERROR] = 0
    I1 = LENGTH + 2
    I2 = I1 + L
    I3 = I2 + L
    I4 = I3 + L
    I5 = I4 + L
    I6 = I5 + L
    I7 = I6 + L
    I8 = I7 + K
    I9 = I8 + K
    I10 = I9 + K
    I11 = I10 + K
    I12 = I11 + K
    I13 = 2
    spelip(_INTL, _IORDER, _A, _B, _M, _MBDCND, _BDA, _ALPHA, _BDB, _BETA, _C, _D, _N, _NBDCND, _BDC, _GAMA, _BDD, _XNU, _COFX, _COFY, (W_, oW+I1), (W_, oW+I2), (W_, oW+I3), (W_, oW+I4), (W_, oW+I5), (W_, oW+I6), (W_, oW+I7), (W_, oW+I8), (W_, oW+I9), (W_, oW+I10), (W_, oW+I11), (W_, oW+I12), _GRHS, _USOL, _IDMN, (W_, oW+I13), _PERTRB, _IERROR)
    return
