from .._rt import sqrt
from .pvalue import pvalue
from .xermsg import xermsg

CO = [-13.08685, -2.4648165, -3.3846535, -1.2973162, -3.3381146, -1.7812271, -3.2578406, -1.6589279, 
    -1.6282703, -1.3152745, -3.2640179, -1.9829776]

def polfit(_N, _X, _Y, _W, _MAXDEG, _NDEG, _EPS, _R, _IERR, _A):
    """Fit discrete data in a least squares sense by polynomials in one variable."""
    N = _N[0][_N[1]]
    MAXDEG = _MAXDEG[0][_MAXDEG[1]]
    NDEG_, oNDEG = _NDEG
    EPS_, oEPS = _EPS
    IERR_, oIERR = _IERR
    YP_ = [0.0]
    TEMD1 = TEMD2 = XM = ETST = W11 = SIGJ = SIGJM1 = W1 = TEMP = DEGF = DEN = FCRIT = 0.0
    F = SIGPAS = SIG = 0.0
    M = MOP1 = I = IDEGF = KSIG = K1 = K2 = K3 = K4 = K5 = K4PI = K5PI = 0
    J = JP1 = K1PJ = K2PJ = K3PI = JPAS = NFAIL = NDER = 0
    X_, oX_ = _X
    oX = oX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    W_, oW_ = _W
    oW = oW_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    A_, oA_ = _A
    oA = oA_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            M = abs(N)
            if M == 0:
                IERR_[oIERR] = 2
                xermsg((['SLATEC'], 0), (['POLFIT'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
                return
            if MAXDEG < 0:
                IERR_[oIERR] = 2
                xermsg((['SLATEC'], 0), (['POLFIT'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
                return
            A_[oA+1] = float(MAXDEG)
            MOP1 = MAXDEG + 1
            if M < MOP1:
                IERR_[oIERR] = 2
                xermsg((['SLATEC'], 0), (['POLFIT'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
                return
            if EPS_[oEPS] < 0.0 and M == MOP1:
                IERR_[oIERR] = 2
                xermsg((['SLATEC'], 0), (['POLFIT'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
                return
            XM = float(M)
            ETST = EPS_[oEPS]*EPS_[oEPS]*XM
            if not W_[oW+1] < 0.0:
                for I in range(1, M + 1):
                    if W_[oW+I] <= 0.0:
                        IERR_[oIERR] = 2
                        xermsg((['SLATEC'], 0), (['POLFIT'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
                        return
            else:
                for I in range(1, M + 1):
                    W_[oW+I] = 1.0
            if not EPS_[oEPS] >= 0.0:
                if not EPS_[oEPS] > -0.55:
                    IDEGF = M - MAXDEG - 1
                    KSIG = 1
                    if IDEGF < 10:
                        KSIG = 2
                    if IDEGF < 5:
                        KSIG = 3
                    _p1 = 8
                    continue
                KSIG = 1
                if EPS_[oEPS] < -0.03:
                    KSIG = 2
                if EPS_[oEPS] < -0.07:
                    KSIG = 3
            _p1 = 8
        if _p1 == 8:
            K1 = MAXDEG + 1
            K2 = K1 + MAXDEG
            K3 = K2 + MAXDEG + 2
            K4 = K3 + M
            K5 = K4 + M
            for I in range(2, K4 + 1):
                A_[oA+I] = 0.0
            W11 = 0.0
            if not N < 0:
                for I in range(1, M + 1):
                    K4PI = K4 + I
                    A_[oA+K4PI] = 1.0
                    W11 = W11 + W_[oW+I]
            else:
                for I in range(1, M + 1):
                    K4PI = K4 + I
                    W11 = W11 + W_[oW+I]*A_[oA+K4PI]**2
            TEMD1 = 0.0
            for I in range(1, M + 1):
                K4PI = K4 + I
                TEMD1 = TEMD1 + W_[oW+I]*Y_[oY+I]*A_[oA+K4PI]
            TEMD1 = TEMD1/W11
            A_[oA+K2+1] = TEMD1
            SIGJ = 0.0
            for I in range(1, M + 1):
                K4PI = K4 + I
                K5PI = K5 + I
                TEMD2 = TEMD1*A_[oA+K4PI]
                R_[oR+I] = TEMD2
                A_[oA+K5PI] = TEMD2 - R_[oR+I]
                SIGJ = SIGJ + W_[oW+I]*(Y_[oY+I] - R_[oR+I] - A_[oA+K5PI])**2
            J = 0
            _t2 = EPS_[oEPS]
            if _t2 < 0:
                _p1 = 24
                continue
            if _t2 == 0:
                _p1 = 26
                continue
            _p1 = 27
            continue
        if _p1 == 16:
            J = J + 1
            JP1 = J + 1
            K1PJ = K1 + J
            K2PJ = K2 + J
            SIGJM1 = SIGJ
            if J > 1:
                A_[oA+K1PJ] = W11/W1
            TEMD1 = 0.0
            for I in range(1, M + 1):
                K4PI = K4 + I
                TEMD2 = A_[oA+K4PI]
                TEMD1 = TEMD1 + X_[oX+I]*W_[oW+I]*TEMD2*TEMD2
            A_[oA+JP1] = TEMD1/W11
            W1 = W11
            W11 = 0.0
            for I in range(1, M + 1):
                K3PI = K3 + I
                K4PI = K4 + I
                TEMP = A_[oA+K3PI]
                A_[oA+K3PI] = A_[oA+K4PI]
                A_[oA+K4PI] = (X_[oX+I] - A_[oA+JP1])*A_[oA+K3PI] - A_[oA+K1PJ]*TEMP
                W11 = W11 + W_[oW+I]*A_[oA+K4PI]**2
            TEMD1 = 0.0
            for I in range(1, M + 1):
                K4PI = K4 + I
                K5PI = K5 + I
                TEMD2 = W_[oW+I]*(Y_[oY+I] - R_[oR+I] - A_[oA+K5PI])*A_[oA+K4PI]
                TEMD1 = TEMD1 + TEMD2
            TEMD1 = TEMD1/W11
            A_[oA+K2PJ+1] = TEMD1
            SIGJ = 0.0
            for I in range(1, M + 1):
                K4PI = K4 + I
                K5PI = K5 + I
                TEMD2 = R_[oR+I] + A_[oA+K5PI] + TEMD1*A_[oA+K4PI]
                R_[oR+I] = TEMD2
                A_[oA+K5PI] = TEMD2 - R_[oR+I]
                SIGJ = SIGJ + W_[oW+I]*(Y_[oY+I] - R_[oR+I] - A_[oA+K5PI])**2
            _t3 = EPS_[oEPS]
            if _t3 < 0:
                _p1 = 23
                continue
            if _t3 == 0:
                _p1 = 26
                continue
            _p1 = 27
            continue
        if _p1 == 23:
            if SIGJ == 0.0:
                _p1 = 29
                continue
            DEGF = float(M - J - 1)
            DEN = (CO[KSIG*4-1]*DEGF + 1.0)*DEGF
            FCRIT = ((CO[KSIG*4-2]*DEGF + CO[KSIG*4-3])*DEGF + CO[KSIG*4-4])/DEN
            FCRIT = FCRIT*FCRIT
            F = (SIGJM1 - SIGJ)*DEGF/SIGJ
            if F < FCRIT:
                _p1 = 25
                continue
            _p1 = 24
        if _p1 == 24:
            SIGPAS = SIGJ
            JPAS = J
            NFAIL = 0
            if MAXDEG == J:
                _p1 = 32
                continue
            _p1 = 16
            continue
        if _p1 == 25:
            NFAIL = NFAIL + 1
            if NFAIL >= 3:
                _p1 = 29
                continue
            if MAXDEG == J:
                _p1 = 32
                continue
            _p1 = 16
            continue
        if _p1 == 26:
            if MAXDEG == J:
                _p1 = 28
                continue
            _p1 = 16
            continue
        if _p1 == 27:
            if not SIGJ <= ETST:
                if MAXDEG == J:
                    _p1 = 31
                    continue
                _p1 = 16
                continue
            _p1 = 28
        if _p1 == 28:
            IERR_[oIERR] = 1
            NDEG_[oNDEG] = J
            SIG = SIGJ
            _p1 = 33
            continue
        if _p1 == 29:
            IERR_[oIERR] = 1
            NDEG_[oNDEG] = JPAS
            SIG = SIGPAS
            _p1 = 33
            continue
        if _p1 == 31:
            IERR_[oIERR] = 3
            NDEG_[oNDEG] = MAXDEG
            SIG = SIGJ
            _p1 = 33
            continue
        if _p1 == 32:
            IERR_[oIERR] = 4
            NDEG_[oNDEG] = JPAS
            SIG = SIGPAS
            _p1 = 33
        if _p1 == 33:
            A_[oA+K3] = float(NDEG_[oNDEG])
            if EPS_[oEPS] >= 0.0 or NDEG_[oNDEG] == MAXDEG:
                EPS_[oEPS] = sqrt(SIG/XM)
                return
            NDER = 0
            for I in range(1, M + 1):
                pvalue(_NDEG, ([NDER], 0), (X_, oX+I), (R_, oR+I), (YP_, 0), _A)
            EPS_[oEPS] = sqrt(SIG/XM)
            return
        break
