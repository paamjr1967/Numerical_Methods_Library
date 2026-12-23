from .hwscs1 import hwscs1
from .pimach import pimach

def hwscsp(_INTL, _TS, _TF, _M, _MBDCND, _BDTS, _BDTF, _RS, _RF, _N, _NBDCND, _BDRS, _BDRF, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve a finite difference approximation to the modified Helmholtz equation in spherical coordinates assuming axisymmetry  (no dependence on longitude)."""
    INTL = _INTL[0][_INTL[1]]
    TS = _TS[0][_TS[1]]
    TF = _TF[0][_TF[1]]
    M = _M[0][_M[1]]
    MBDCND = _MBDCND[0][_MBDCND[1]]
    RS = _RS[0][_RS[1]]
    RF = _RF[0][_RF[1]]
    N = _N[0][_N[1]]
    NBDCND = _NBDCND[0][_NBDCND[1]]
    ELMBDA = _ELMBDA[0][_ELMBDA[1]]
    IDIMF = _IDIMF[0][_IDIMF[1]]
    PERTRB_, oPERTRB = _PERTRB
    IERROR_, oIERROR = _IERROR
    PI = DUM = 0.0
    NCK = L = K = NP1 = MP1 = I1 = I2 = I3 = I4 = I5 = I6 = I7 = 0
    I8 = I9 = I10 = 0
    BDTS_, oBDTS_ = _BDTS
    oBDTS = oBDTS_ - 1
    BDTF_, oBDTF_ = _BDTF
    oBDTF = oBDTF_ - 1
    BDRS_, oBDRS_ = _BDRS
    oBDRS = oBDRS_ - 1
    BDRF_, oBDRF_ = _BDRF
    oBDRF = oBDRF_ - 1
    F_, oF_ = _F
    s1F = IDIMF
    oF = oF_ - s1F - 1
    W_, oW_ = _W
    oW = oW_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            PI = pimach(([DUM], 0))
            IERROR_[oIERROR] = 0
            if TS < 0.0 or TF > PI:
                IERROR_[oIERROR] = 1
            if TS >= TF:
                IERROR_[oIERROR] = 2
            if M < 5:
                IERROR_[oIERROR] = 3
            if MBDCND < 1 or MBDCND > 9:
                IERROR_[oIERROR] = 4
            if RS < 0.0:
                IERROR_[oIERROR] = 5
            if RS >= RF:
                IERROR_[oIERROR] = 6
            if N < 5:
                IERROR_[oIERROR] = 7
            if NBDCND < 1 or NBDCND > 6:
                IERROR_[oIERROR] = 8
            if ELMBDA > 0.0:
                IERROR_[oIERROR] = 9
            if IDIMF < M + 1:
                IERROR_[oIERROR] = 10
            if ELMBDA != 0.0 and MBDCND >= 5:
                IERROR_[oIERROR] = 11
            if ELMBDA != 0.0 and (NBDCND == 5 or NBDCND == 6):
                IERROR_[oIERROR] = 12
            if (MBDCND == 5 or MBDCND == 6 or MBDCND == 9) and TS != 0.0:
                IERROR_[oIERROR] = 13
            if MBDCND >= 7 and TF != PI:
                IERROR_[oIERROR] = 14
            if TS == 0.0 and (MBDCND == 4 or MBDCND == 8 or MBDCND == 3):
                IERROR_[oIERROR] = 15
            if TF == PI and (MBDCND == 2 or MBDCND == 3 or MBDCND == 6):
                IERROR_[oIERROR] = 16
            if NBDCND >= 5 and RS != 0.0:
                IERROR_[oIERROR] = 17
            if NBDCND >= 5 and (MBDCND == 1 or MBDCND == 2 or MBDCND == 5 or MBDCND == 7):
                IERROR_[oIERROR] = 18
            if IERROR_[oIERROR] != 0 and IERROR_[oIERROR] != 9:
                return
            NCK = N
            _t2 = NBDCND
            if _t2 == 1:
                _p1 = 101
                continue
            if _t2 == 2:
                _p1 = 103
                continue
            if _t2 == 3:
                _p1 = 102
                continue
            if _t2 == 4:
                _p1 = 103
                continue
            if _t2 == 5:
                _p1 = 101
                continue
            if _t2 == 6:
                _p1 = 103
                continue
            _p1 = 101
        if _p1 == 101:
            NCK = NCK - 1
            _p1 = 103
            continue
        if _p1 == 102:
            NCK = NCK + 1
            _p1 = 103
        if _p1 == 103:
            L = 2
            K = 1
            while True:
                L = L + L
                K = K + 1
                _t3 = NCK - L
                if _t3 <= 0:
                    _p1 = 105
                    _j = 105
                    break
                continue
            if _j:
                _j = 0; continue
            _p1 = 105
        if _p1 == 105:
            L = L + L
            NP1 = N + 1
            MP1 = M + 1
            I1 = (K - 2)*L + K + max(2*N, 6*M) + 13
            I2 = I1 + NP1
            I3 = I2 + NP1
            I4 = I3 + NP1
            I5 = I4 + NP1
            I6 = I5 + NP1
            I7 = I6 + MP1
            I8 = I7 + MP1
            I9 = I8 + MP1
            I10 = I9 + MP1
            W_[oW+1] = float(I10 + M)
            hwscs1(_INTL, _TS, _TF, _M, _MBDCND, _BDTS, _BDTF, _RS, _RF, _N, _NBDCND, _BDRS, _BDRF, _ELMBDA, _F, _IDIMF, _PERTRB, (W_, oW+2), (W_, oW+I1), (W_, oW+I2), (W_, oW+I3), (W_, oW+I4), (W_, oW+I5), (W_, oW+I6), (W_, oW+I7), (W_, oW+I8), (W_, oW+I9), (W_, oW+I10))
            return
        break
