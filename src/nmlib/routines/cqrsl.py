from .._rt import _idiv, _imod
from .caxpy import caxpy
from .ccopy import ccopy
from .cdotc import cdotc

def cqrsl(_X, _LDX, _N, _K, _QRAUX, _Y, _QY, _QTY, _B, _RSD, _XB, _JOB, _INFO):
    """Apply the output of CQRDC to compute coordinate transfor- mations, projections, and least squares solutions."""
    LDX = _LDX[0][_LDX[1]]
    N = _N[0][_N[1]]
    K = _K[0][_K[1]]
    JOB = _JOB[0][_JOB[1]]
    INFO_, oINFO = _INFO
    I = J = JJ = JU = KP1 = 0
    T = TEMP = ZDUM = complex(0.0, 0.0)
    CB = CQY = CQTY = CR = CXB = False
    X_, oX_ = _X
    s1X = LDX
    oX = oX_ - s1X - 1
    QRAUX_, oQRAUX_ = _QRAUX
    oQRAUX = oQRAUX_ - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    QY_, oQY_ = _QY
    oQY = oQY_ - 1
    QTY_, oQTY_ = _QTY
    oQTY = oQTY_ - 1
    B_, oB_ = _B
    oB = oB_ - 1
    RSD_, oRSD_ = _RSD
    oRSD = oRSD_ - 1
    XB_, oXB_ = _XB
    oXB = oXB_ - 1
    def CABS1(ZDUM_f): return abs(ZDUM_f.real) + abs(ZDUM_f.imag)
    _j = 0
    INFO_[oINFO] = 0
    CQY = _idiv(JOB, 10000) != 0
    CQTY = _imod(JOB, 10000) != 0
    CB = _idiv(_imod(JOB, 1000), 100) != 0
    CR = _idiv(_imod(JOB, 100), 10) != 0
    CXB = _imod(JOB, 10) != 0
    JU = min(K, N - 1)
    if JU == 0:
        if CQY:
            QY_[oQY+1] = Y_[oY+1]
        if CQTY:
            QTY_[oQTY+1] = Y_[oY+1]
        if CXB:
            XB_[oXB+1] = Y_[oY+1]
        if CB:
            if CABS1(X_[oX+s1X+1]) == 0.0:
                INFO_[oINFO] = 1
            else:
                B_[oB+1] = Y_[oY+1]/X_[oX+s1X+1]
        if CR:
            RSD_[oRSD+1] = complex(0.0, 0.0)
        return
    if CQY:
        ccopy(_N, _Y, ([1], 0), _QY, ([1], 0))
    if CQTY:
        ccopy(_N, _Y, ([1], 0), _QTY, ([1], 0))
    if CQY:
        for JJ in range(1, JU + 1):
            J = JU - JJ + 1
            if CABS1(QRAUX_[oQRAUX+J]) != 0.0:
                TEMP = X_[oX+J+J*s1X]
                X_[oX+J+J*s1X] = QRAUX_[oQRAUX+J]
                T = -(cdotc(([N - J + 1], 0), (X_, oX+J+J*s1X), ([1], 0), (QY_, oQY+J), ([1], 0))/X_[oX+J+J*s1X])
                caxpy(([N - J + 1], 0), ([T], 0), (X_, oX+J+J*s1X), ([1], 0), (QY_, oQY+J), ([1], 0))
                X_[oX+J+J*s1X] = TEMP
    if CQTY:
        _r1 = range(1, JU + 1)
        for J in _r1:
            if CABS1(QRAUX_[oQRAUX+J]) != 0.0:
                TEMP = X_[oX+J+J*s1X]
                X_[oX+J+J*s1X] = QRAUX_[oQRAUX+J]
                T = -(cdotc(([N - J + 1], 0), (X_, oX+J+J*s1X), ([1], 0), (QTY_, oQTY+J), ([1], 0))/X_[oX+J+J*s1X])
                caxpy(([N - J + 1], 0), ([T], 0), (X_, oX+J+J*s1X), ([1], 0), (QTY_, oQTY+J), ([1], 0))
                X_[oX+J+J*s1X] = TEMP
        else: J = _r1.start + len(_r1)*_r1.step
    if CB:
        ccopy(_K, _QTY, ([1], 0), _B, ([1], 0))
    KP1 = K + 1
    if CXB:
        ccopy(_K, _QTY, ([1], 0), _XB, ([1], 0))
    if CR and K < N:
        ccopy(([N - K], 0), (QTY_, oQTY+KP1), ([1], 0), (RSD_, oRSD+KP1), ([1], 0))
    if not (not CXB or KP1 > N):
        for I in range(KP1, N + 1):
            XB_[oXB+I] = complex(0.0, 0.0)
    if CR:
        for I in range(1, K + 1):
            RSD_[oRSD+I] = complex(0.0, 0.0)
    if CB:
        _p2 = 0
        while True:
            if _p2 == 0:
                for JJ in range(1, K + 1):
                    J = K - JJ + 1
                    if CABS1(X_[oX+J+J*s1X]) == 0.0:
                        INFO_[oINFO] = J
                        _p2 = 180
                        _j = 180
                        break
                    B_[oB+J] = B_[oB+J]/X_[oX+J+J*s1X]
                    if J != 1:
                        T = -B_[oB+J]
                        caxpy(([J - 1], 0), ([T], 0), (X_, oX+J*s1X+1), ([1], 0), _B, ([1], 0))
                if _j:
                    _j = 0; continue
                _p2 = 180
            if _p2 == 180:
                pass
            break
    if not CR and not CXB:
        return
    for JJ in range(1, JU + 1):
        J = JU - JJ + 1
        if CABS1(QRAUX_[oQRAUX+J]) != 0.0:
            TEMP = X_[oX+J+J*s1X]
            X_[oX+J+J*s1X] = QRAUX_[oQRAUX+J]
            if CR:
                T = -(cdotc(([N - J + 1], 0), (X_, oX+J+J*s1X), ([1], 0), (RSD_, oRSD+J), ([1], 0))/X_[oX+J+J*s1X])
                caxpy(([N - J + 1], 0), ([T], 0), (X_, oX+J+J*s1X), ([1], 0), (RSD_, oRSD+J), ([1], 0))
            if CXB:
                T = -(cdotc(([N - J + 1], 0), (X_, oX+J+J*s1X), ([1], 0), (XB_, oXB+J), ([1], 0))/X_[oX+J+J*s1X])
                caxpy(([N - J + 1], 0), ([T], 0), (X_, oX+J+J*s1X), ([1], 0), (XB_, oXB+J), ([1], 0))
            X_[oX+J+J*s1X] = TEMP
    return
