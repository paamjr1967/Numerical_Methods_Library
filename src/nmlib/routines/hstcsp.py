from .hstcs1 import hstcs1
from .pimach import pimach

def hstcsp(_INTL, _A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve the standard five-point finite difference approximation on a staggered grid to the modified Helmholtz equation in spherical coordinates assuming axisymmetry (no dependence on longitude)."""
    INTL = _INTL[0][_INTL[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    M_, oM = _M
    MBDCND = _MBDCND[0][_MBDCND[1]]
    C = _C[0][_C[1]]
    D = _D[0][_D[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ELMBDA = _ELMBDA[0][_ELMBDA[1]]
    IDIMF = _IDIMF[0][_IDIMF[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERROR_, oIERROR = _IERROR
    IERR1_ = [0]
    PI = DUM = 0.0
    IWBM = IWCM = IWAN = IWBN = IWCN = IWSNTH = IWRSQ = IWWRK = 0
    BDA_, oBDA_ = _BDA
    oBDA = oBDA_ - 1
    BDB_, oBDB_ = _BDB
    oBDB = oBDB_ - 1
    BDC_, oBDC_ = _BDC
    oBDC = oBDC_ - 1
    BDD_, oBDD_ = _BDD
    oBDD = oBDD_ - 1
    F_, oF_ = _F
    s1F = IDIMF
    oF = oF_ - s1F - 1
    W_, oW_ = _W
    oW = oW_ - 1
    PI = pimach(([DUM], 0))
    IERROR_[oIERROR] = 0
    if A < 0.0 or B > PI:
        IERROR_[oIERROR] = 1
    if A >= B:
        IERROR_[oIERROR] = 2
    if MBDCND < 1 or MBDCND > 9:
        IERROR_[oIERROR] = 3
    if C < 0.0:
        IERROR_[oIERROR] = 4
    if C >= D:
        IERROR_[oIERROR] = 5
    if NBDCND < 1 or NBDCND > 6:
        IERROR_[oIERROR] = 6
    if N < 5:
        IERROR_[oIERROR] = 7
    if (NBDCND == 5 or NBDCND == 6) and (MBDCND == 1 or MBDCND == 2 or MBDCND == 4 or MBDCND == 5 or MBDCND == 7):
        IERROR_[oIERROR] = 8
    if C > 0.0 and NBDCND >= 5:
        IERROR_[oIERROR] = 9
    if IDIMF < M_[oM]:
        IERROR_[oIERROR] = 11
    if M_[oM] < 5:
        IERROR_[oIERROR] = 12
    if A == 0.0 and MBDCND != 5 and MBDCND != 6 and MBDCND != 9:
        IERROR_[oIERROR] = 13
    if B == PI and MBDCND <= 6:
        IERROR_[oIERROR] = 14
    if A > 0.0 and (MBDCND == 5 or MBDCND == 6 or MBDCND == 9):
        IERROR_[oIERROR] = 15
    if B < PI and MBDCND >= 7:
        IERROR_[oIERROR] = 16
    if ELMBDA != 0.0 and NBDCND >= 5:
        IERROR_[oIERROR] = 17
    if IERROR_[oIERROR] != 0:
        return
    IWBM = M_[oM] + 1
    IWCM = IWBM + M_[oM]
    IWAN = IWCM + M_[oM]
    IWBN = IWAN + N
    IWCN = IWBN + N
    IWSNTH = IWCN + N
    IWRSQ = IWSNTH + M_[oM]
    IWWRK = IWRSQ + N
    IERR1_[0] = 0
    hstcs1(_INTL, _A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, (IERR1_, 0), _W, (W_, oW+IWBM), (W_, oW+IWCM), (W_, oW+IWAN), (W_, oW+IWBN), (W_, oW+IWCN), (W_, oW+IWSNTH), (W_, oW+IWRSQ), (W_, oW+IWWRK))
    W_[oW+1] = W_[oW+IWWRK] + IWWRK - 1
    IERROR_[oIERROR] = IERR1_[0]
    return
