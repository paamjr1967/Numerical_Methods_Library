from .genbun import genbun
from .poistg import poistg

def hstcrt(_A, _B, _M, _MBDCND, _BDA, _BDB, _C, _D, _N, _NBDCND, _BDC, _BDD, _ELMBDA, _F, _IDIMF, _PERTRB, _IERROR, _W):
    """Solve the standard five-point finite difference approximation on a staggered grid to the Helmholtz equation in Cartesian coordinates."""
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    M = _M[0][_M[1]]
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
    NPEROD = MPEROD = NP = MP = ID2 = ID3 = ID4 = I = J = 0
    DELTAX = TWDELX = DELXSQ = DELTAY = TWDELY = DELYSQ = TWDYSQ = S = ST2 = 0.0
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
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if A >= B:
                IERROR_[oIERROR] = 1
            if MBDCND < 0 or MBDCND > 4:
                IERROR_[oIERROR] = 2
            if C >= D:
                IERROR_[oIERROR] = 3
            if N <= 2:
                IERROR_[oIERROR] = 4
            if NBDCND < 0 or NBDCND > 4:
                IERROR_[oIERROR] = 5
            if IDIMF < M:
                IERROR_[oIERROR] = 7
            if M <= 2:
                IERROR_[oIERROR] = 8
            if IERROR_[oIERROR] != 0:
                return
            NPEROD = NBDCND
            MPEROD = 0
            if MBDCND > 0:
                MPEROD = 1
            DELTAX = (B - A)/M
            TWDELX = 1.0/DELTAX
            DELXSQ = 2.0/(DELTAX*DELTAX)
            DELTAY = (D - C)/N
            TWDELY = 1.0/DELTAY
            DELYSQ = DELTAY*DELTAY
            TWDYSQ = 2.0/DELYSQ
            NP = NBDCND + 1
            MP = MBDCND + 1
            ID2 = M
            ID3 = ID2 + M
            ID4 = ID3 + M
            S = (DELTAY/DELTAX)**2
            ST2 = 2.0*S
            for I in range(1, M + 1):
                W_[oW+I] = S
                J = ID2 + I
                W_[oW+J] = -ST2 + ELMBDA*DELYSQ
                J = ID3 + I
                W_[oW+J] = S
            _t2 = MP
            if _t2 == 1:
                _p1 = 111
                continue
            if _t2 == 2:
                _p1 = 102
                continue
            if _t2 == 3:
                _p1 = 102
                continue
            if _t2 == 4:
                _p1 = 104
                continue
            if _t2 == 5:
                _p1 = 104
                continue
            _p1 = 102
        if _p1 == 102:
            _r3 = range(1, N + 1)
            for J in _r3:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] - BDA_[oBDA+J]*DELXSQ
            else: J = _r3.start + len(_r3)*_r3.step
            W_[oW+ID2+1] = W_[oW+ID2+1] - W_[oW+1]
            _p1 = 106
            continue
        if _p1 == 104:
            _r4 = range(1, N + 1)
            for J in _r4:
                F_[oF+J*s1F+1] = F_[oF+J*s1F+1] + BDA_[oBDA+J]*TWDELX
            else: J = _r4.start + len(_r4)*_r4.step
            W_[oW+ID2+1] = W_[oW+ID2+1] + W_[oW+1]
            _p1 = 106
        if _p1 == 106:
            _t5 = MP
            if _t5 == 1:
                _p1 = 111
                continue
            if _t5 == 2:
                _p1 = 107
                continue
            if _t5 == 3:
                _p1 = 109
                continue
            if _t5 == 4:
                _p1 = 109
                continue
            if _t5 == 5:
                _p1 = 107
                continue
            _p1 = 107
        if _p1 == 107:
            _r6 = range(1, N + 1)
            for J in _r6:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - BDB_[oBDB+J]*DELXSQ
            else: J = _r6.start + len(_r6)*_r6.step
            W_[oW+ID3] = W_[oW+ID3] - W_[oW+1]
            _p1 = 111
            continue
        if _p1 == 109:
            _r7 = range(1, N + 1)
            for J in _r7:
                F_[oF+M+J*s1F] = F_[oF+M+J*s1F] - BDB_[oBDB+J]*TWDELX
            else: J = _r7.start + len(_r7)*_r7.step
            W_[oW+ID3] = W_[oW+ID3] + W_[oW+1]
            _p1 = 111
        if _p1 == 111:
            _t8 = NP
            if _t8 == 1:
                _p1 = 121
                continue
            if _t8 == 2:
                _p1 = 112
                continue
            if _t8 == 3:
                _p1 = 112
                continue
            if _t8 == 4:
                _p1 = 114
                continue
            if _t8 == 5:
                _p1 = 114
                continue
            _p1 = 112
        if _p1 == 112:
            for I in range(1, M + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] - BDC_[oBDC+I]*TWDYSQ
            _p1 = 116
            continue
        if _p1 == 114:
            for I in range(1, M + 1):
                F_[oF+I+s1F] = F_[oF+I+s1F] + BDC_[oBDC+I]*TWDELY
            _p1 = 116
        if _p1 == 116:
            _t9 = NP
            if _t9 == 1:
                _p1 = 121
                continue
            if _t9 == 2:
                _p1 = 117
                continue
            if _t9 == 3:
                _p1 = 119
                continue
            if _t9 == 4:
                _p1 = 119
                continue
            if _t9 == 5:
                _p1 = 117
                continue
            _p1 = 117
        if _p1 == 117:
            for I in range(1, M + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - BDD_[oBDD+I]*TWDYSQ
            _p1 = 121
            continue
        if _p1 == 119:
            for I in range(1, M + 1):
                F_[oF+I+N*s1F] = F_[oF+I+N*s1F] - BDD_[oBDD+I]*TWDELY
            _p1 = 121
        if _p1 == 121:
            for I in range(1, M + 1):
                _r10 = range(1, N + 1)
                for J in _r10:
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F]*DELYSQ
                else: J = _r10.start + len(_r10)*_r10.step
            if MPEROD != 0:
                W_[oW+1] = 0.0
                W_[oW+ID4] = 0.0
            PERTRB_[oPERTRB] = 0.0
            _t11 = ELMBDA
            if _t11 < 0:
                _p1 = 133
                continue
            if _t11 == 0:
                _p1 = 126
                continue
            _p1 = 125
            continue
        if _p1 == 125:
            IERROR_[oIERROR] = 6
            _p1 = 133
            continue
        if _p1 == 126:
            _t12 = MP
            if _t12 == 1:
                _p1 = 127
                continue
            if _t12 == 2:
                _p1 = 133
                continue
            if _t12 == 3:
                _p1 = 133
                continue
            if _t12 == 4:
                _p1 = 127
                continue
            if _t12 == 5:
                _p1 = 133
                continue
            _p1 = 127
        if _p1 == 127:
            _t13 = NP
            if _t13 == 1:
                _p1 = 128
                continue
            if _t13 == 2:
                _p1 = 133
                continue
            if _t13 == 3:
                _p1 = 133
                continue
            if _t13 == 4:
                _p1 = 128
                continue
            if _t13 == 5:
                _p1 = 133
                continue
            _p1 = 128
        if _p1 == 128:
            S = 0.0
            _r14 = range(1, N + 1)
            for J in _r14:
                for I in range(1, M + 1):
                    S = S + F_[oF+I+J*s1F]
            else: J = _r14.start + len(_r14)*_r14.step
            PERTRB_[oPERTRB] = S/(M*N)
            _r15 = range(1, N + 1)
            for J in _r15:
                for I in range(1, M + 1):
                    F_[oF+I+J*s1F] = F_[oF+I+J*s1F] - PERTRB_[oPERTRB]
            else: J = _r15.start + len(_r15)*_r15.step
            PERTRB_[oPERTRB] = PERTRB_[oPERTRB]/DELYSQ
            _p1 = 133
        if _p1 == 133:
            if NPEROD == 0:
                genbun(([NPEROD], 0), _N, ([MPEROD], 0), _M, (W_, oW+1), (W_, oW+ID2+1), (W_, oW+ID3+1), _IDIMF, _F, (IERR1_, 0), (W_, oW+ID4+1))
                W_[oW+1] = W_[oW+ID4+1] + 3*M
                return
            poistg(([NPEROD], 0), _N, ([MPEROD], 0), _M, (W_, oW+1), (W_, oW+ID2+1), (W_, oW+ID3+1), _IDIMF, _F, (IERR1_, 0), (W_, oW+ID4+1))
            W_[oW+1] = W_[oW+ID4+1] + 3*M
            return
        break
