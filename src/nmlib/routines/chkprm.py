def chkprm(_INTL, _IORDER, _A, _B, _M, _MBDCND, _C, _D, _N, _NBDCND, _COFX, _COFY, _IDMN, _IERROR):
    """Subsidiary to SEPELI"""
    INTL = _INTL[0][_INTL[1]]
    IORDER = _IORDER[0][_IORDER[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    C = _C[0][_C[1]]
    D = _D[0][_D[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    IDMN = _IDMN[0][_IDMN[1]]
    IERROR_, oIERROR = _IERROR
    XI_ = [0.0]
    AI_ = [0.0]
    BI_ = [0.0]
    CI_ = [0.0]
    YJ_ = [0.0]
    DJ_ = [0.0]
    EJ_ = [0.0]
    FJ_ = [0.0]
    DLX = DLY = 0.0
    I = J = 0
    IERROR_[oIERROR] = 1
    if A >= B or C >= D:
        return
    IERROR_[oIERROR] = 2
    if MBDCND < 0 or MBDCND > 4:
        return
    IERROR_[oIERROR] = 3
    if NBDCND < 0 or NBDCND > 4:
        return
    IERROR_[oIERROR] = 5
    if IDMN < 7:
        return
    IERROR_[oIERROR] = 6
    if M > IDMN - 1 or M < 6:
        return
    IERROR_[oIERROR] = 7
    if N < 5:
        return
    IERROR_[oIERROR] = 8
    if IORDER != 2 and IORDER != 4:
        return
    IERROR_[oIERROR] = 9
    if INTL != 0 and INTL != 1:
        return
    DLX = (B - A)/M
    DLY = (D - C)/N
    for I in range(2, M + 1):
        XI_[0] = A + (I - 1)*DLX
        _COFX((XI_, 0), (AI_, 0), (BI_, 0), (CI_, 0))
        for J in range(2, N + 1):
            YJ_[0] = C + (J - 1)*DLY
            _COFY((YJ_, 0), (DJ_, 0), (EJ_, 0), (FJ_, 0))
            if not AI_[0]*DJ_[0] > 0.0:
                IERROR_[oIERROR] = 10
                return
    IERROR_[oIERROR] = 0
    return
