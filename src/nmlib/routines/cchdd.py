from .._rt import sqrt
from .cdotc import cdotc
from .scnrm2 import scnrm2

def cchdd(_R, _LDR, _P, _X, _Z, _LDZ, _NZ, _Y, _RHO, _C, _S, _INFO):
    """Downdate an augmented Cholesky decomposition or the triangular factor of an augmented QR decomposition."""
    LDR = _LDR[0][_LDR[1]]
    P = _P[0][_P[1]]
    LDZ = _LDZ[0][_LDZ[1]]
    NZ = _NZ[0][_NZ[1]]
    INFO_, oINFO = _INFO
    I = II = J = 0
    A = ALPHA = AZETA = NORM = SCALE = 0.0
    T = ZETA = B = XX = complex(0.0, 0.0)
    R_, oR_ = _R
    s1R = LDR
    oR = oR_ - s1R - 1
    X_, oX_ = _X
    oX = oX_ - 1
    Z_, oZ_ = _Z
    s1Z = LDZ
    oZ = oZ_ - s1Z - 1
    Y_, oY_ = _Y
    oY = oY_ - 1
    RHO_, oRHO_ = _RHO
    oRHO = oRHO_ - 1
    C_, oC_ = _C
    oC = oC_ - 1
    S_, oS_ = _S
    oS = oS_ - 1
    INFO_[oINFO] = 0
    S_[oS+1] = X_[oX+1].conjugate()/R_[oR+s1R+1].conjugate()
    if not P < 2:
        for J in range(2, P + 1):
            S_[oS+J] = X_[oX+J].conjugate() - cdotc(([J - 1], 0), (R_, oR+J*s1R+1), ([1], 0), _S, ([1], 0))
            S_[oS+J] = S_[oS+J]/R_[oR+J+J*s1R].conjugate()
    NORM = scnrm2(_P, _S, ([1], 0))
    if not NORM < 1.0:
        INFO_[oINFO] = -1
        return
    ALPHA = sqrt(1.0 - NORM*NORM)
    for II in range(1, P + 1):
        I = P - II + 1
        SCALE = ALPHA + abs(S_[oS+I])
        A = ALPHA/SCALE
        B = S_[oS+I]/SCALE
        NORM = sqrt(A*A + B.real**2 + B.imag**2)
        C_[oC+I] = A/NORM
        S_[oS+I] = B.conjugate()/NORM
        ALPHA = SCALE*NORM
    for J in range(1, P + 1):
        XX = complex(0.0, 0.0)
        for II in range(1, J + 1):
            I = J - II + 1
            T = C_[oC+I]*XX + S_[oS+I]*R_[oR+I+J*s1R]
            R_[oR+I+J*s1R] = C_[oC+I]*R_[oR+I+J*s1R] - S_[oS+I].conjugate()*XX
            XX = T
    if NZ < 1:
        return
    for J in range(1, NZ + 1):
        ZETA = Y_[oY+J]
        _r1 = range(1, P + 1)
        for I in _r1:
            Z_[oZ+I+J*s1Z] = (Z_[oZ+I+J*s1Z] - S_[oS+I].conjugate()*ZETA)/C_[oC+I]
            ZETA = C_[oC+I]*ZETA - S_[oS+I]*Z_[oZ+I+J*s1Z]
        else: I = _r1.start + len(_r1)*_r1.step
        AZETA = abs(ZETA)
        if not AZETA <= RHO_[oRHO+J]:
            INFO_[oINFO] = 1
            RHO_[oRHO+J] = -1.0
        else:
            RHO_[oRHO+J] = RHO_[oRHO+J]*sqrt(1.0 - (AZETA/RHO_[oRHO+J])**2)
    return
