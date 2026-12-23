from .._rt import sqrt
from .crotg import crotg

def cchud(_R, _LDR, _P, _X, _Z, _LDZ, _NZ, _Y, _RHO, _C, _S):
    """Update an augmented Cholesky decomposition of the triangular part of an augmented QR decomposition."""
    LDR = _LDR[0][_LDR[1]]
    P = _P[0][_P[1]]
    LDZ = _LDZ[0][_LDZ[1]]
    NZ = _NZ[0][_NZ[1]]
    I = J = JM1 = 0
    AZETA = SCALE = 0.0
    T = XJ = ZETA = complex(0.0, 0.0)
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
    for J in range(1, P + 1):
        XJ = X_[oX+J]
        JM1 = J - 1
        if not JM1 < 1:
            for I in range(1, JM1 + 1):
                T = C_[oC+I]*R_[oR+I+J*s1R] + S_[oS+I]*XJ
                XJ = C_[oC+I]*XJ - S_[oS+I].conjugate()*R_[oR+I+J*s1R]
                R_[oR+I+J*s1R] = T
        crotg((R_, oR+J+J*s1R), ([XJ], 0), (C_, oC+J), (S_, oS+J))
    if NZ < 1:
        return
    for J in range(1, NZ + 1):
        ZETA = Y_[oY+J]
        for I in range(1, P + 1):
            T = C_[oC+I]*Z_[oZ+I+J*s1Z] + S_[oS+I]*ZETA
            ZETA = C_[oC+I]*ZETA - S_[oS+I].conjugate()*Z_[oZ+I+J*s1Z]
            Z_[oZ+I+J*s1Z] = T
        AZETA = abs(ZETA)
        if not (AZETA == 0.0 or RHO_[oRHO+J] < 0.0):
            SCALE = AZETA + RHO_[oRHO+J]
            RHO_[oRHO+J] = SCALE*sqrt((AZETA/SCALE)**2 + (RHO_[oRHO+J]/SCALE)**2)
    return
