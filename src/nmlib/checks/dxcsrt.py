from .._rt import _fmod, _ipow, sin
from ..routines.dxadd import dxadd
from ..routines.dxadj import dxadj
from ..routines.dxred import dxred

def dxcsrt(_DNU1, _NUDIFF, _MU1, _MU2, _THETA, _P, _Q, _R, _IP, _IQ, _IR, _C1, _IC1, _C2, _IC2, _IERROR):
    """TO COMPUTE CHECK VALUES FOR LEGENDRE FUNCTIONS"""
    DNU1 = _DNU1[0][_DNU1[1]]
    NUDIFF = _NUDIFF[0][_NUDIFF[1]]
    MU1 = _MU1[0][_MU1[1]]
    MU2 = _MU2[0][_MU2[1]]
    THETA = _THETA[0][_THETA[1]]
    IERROR_, oIERROR = _IERROR
    X1_ = [0.0]
    X2_ = [0.0]
    IX1_ = [0]
    IX2_ = [0]
    DMU = DMU1 = NU = SX = 0.0
    L = LM1 = I = K = J = MU = 0
    P_, oP_ = _P
    oP = oP_ - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    R_, oR_ = _R
    oR = oR_ - 1
    IP_, oIP_ = _IP
    oIP = oIP_ - 1
    IQ_, oIQ_ = _IQ
    oIQ = oIQ_ - 1
    IR_, oIR_ = _IR
    oIR = oIR_ - 1
    C1_, oC1_ = _C1
    oC1 = oC1_ - 1
    IC1_, oIC1_ = _IC1
    oIC1 = oIC1_ - 1
    C2_, oC2_ = _C2
    oC2 = oC2_ - 1
    IC2_, oIC2_ = _IC2
    oIC2 = oIC2_ - 1
    IERROR_[oIERROR] = 0
    L = NUDIFF + (MU2 - MU1) + 1
    LM1 = L - 1
    for I in range(1, L + 1):
        dxadj((P_, oP+I), (IP_, oIP+I), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        dxadj((Q_, oQ+I), (IQ_, oIQ+I), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        dxadj((R_, oR+I), (IR_, oIR+I), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
    if not MU2 > MU1:
        DMU1 = float(MU1)
        for I in range(1, LM1 + 1):
            C1_[oC1+I] = 0.0
            C2_[oC2+I] = 0.0
            NU = DNU1 + I - 1.0
            X1_[0] = P_[oP+I+1]*Q_[oQ+I]
            IX1_[0] = IP_[oIP+I+1] + IQ_[oIQ+I]
            dxadj((X1_, 0), (IX1_, 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            X2_[0] = P_[oP+I]*Q_[oQ+I+1]
            IX2_[0] = IP_[oIP+I] + IQ_[oIQ+I+1]
            dxadj((X2_, 0), (IX2_, 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            X1_[0] = (DMU1 + NU + 1.0)*X1_[0]
            X2_[0] = (DMU1 - NU - 1.0)*X2_[0]
            dxadd((X1_, 0), (IX1_, 0), (X2_, 0), (IX2_, 0), (C1_, oC1+I), (IC1_, oIC1+I), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            dxadj((C1_, oC1+I), (IC1_, oIC1+I), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            C1_[oC1+I] = C1_[oC1+I]*_ipow(-1, MU1)
            if not (DMU1 >= NU + 1.0 and _fmod(NU, 1.0) == 0.0):
                X1_[0] = R_[oR+I+1]*Q_[oQ+I]
                IX1_[0] = IR_[oIR+I+1] + IQ_[oIQ+I]
                dxadj((X1_, 0), (IX1_, 0), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                X2_[0] = R_[oR+I]*Q_[oQ+I+1]
                IX2_[0] = IR_[oIR+I] + IQ_[oIQ+I+1]
                dxadj((X2_, 0), (IX2_, 0), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                dxadd((X1_, 0), (IX1_, 0), ([-X2_[0]], 0), (IX2_, 0), (C2_, oC2+I), (IC2_, oIC2+I), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                K = 2*MU1 - 1
                for J in range(1, K + 1):
                    if not K <= 0:
                        C2_[oC2+I] = C2_[oC2+I]/(NU + DMU1 + 1.0 - J)
                    dxadj((C2_, oC2+I), (IC2_, oIC2+I), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                if K <= 0:
                    C2_[oC2+I] = (NU + 1.0)*C2_[oC2+I]
            else:
                C2_[oC2+I] = 0.0
                IC2_[oIC2+I] = 0
    else:
        SX = sin(THETA)
        for I in range(1, LM1 + 1):
            C1_[oC1+I] = 0.0
            C2_[oC2+I] = 0.0
            MU = MU1 + I - 1
            DMU = float(MU)
            X1_[0] = P_[oP+I+1]*Q_[oQ+I]
            IX1_[0] = IP_[oIP+I+1] + IQ_[oIQ+I]
            dxadj((X1_, 0), (IX1_, 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            X2_[0] = P_[oP+I]*Q_[oQ+I+1]
            IX2_[0] = IP_[oIP+I] + IQ_[oIQ+I+1]
            dxadj((X2_, 0), (IX2_, 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            X1_[0] = (DMU + DNU1 + 1.0)*(DMU - DNU1)*X1_[0]
            dxadd((X1_, 0), (IX1_, 0), ([-X2_[0]], 0), (IX2_, 0), (C1_, oC1+I), (IC1_, oIC1+I), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            C1_[oC1+I] = SX*C1_[oC1+I]*_ipow(-1, MU)
            dxadj((C1_, oC1+I), (IC1_, oIC1+I), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            if not (DMU >= DNU1 + 1.0 and _fmod(DNU1, 1.0) == 0.0):
                X1_[0] = R_[oR+I+1]*Q_[oQ+I]
                IX1_[0] = IR_[oIR+I+1] + IQ_[oIQ+I]
                dxadj((X1_, 0), (IX1_, 0), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                X2_[0] = R_[oR+I]*Q_[oQ+I+1]
                IX2_[0] = IR_[oIR+I] + IQ_[oIQ+I+1]
                dxadj((X2_, 0), (IX2_, 0), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                dxadd((X1_, 0), (IX1_, 0), ([-X2_[0]], 0), (IX2_, 0), (C2_, oC2+I), (IC2_, oIC2+I), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                C2_[oC2+I] = C2_[oC2+I]*SX
                K = 2*MU
                if K <= 0:
                    continue
                for J in range(1, K + 1):
                    C2_[oC2+I] = C2_[oC2+I]/(DNU1 + DMU + 1.0 - J)
                    dxadj((C2_, oC2+I), (IC2_, oIC2+I), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
    for I in range(1, LM1 + 1):
        dxred((C1_, oC1+I), (IC1_, oIC1+I), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        dxred((C2_, oC2+I), (IC2_, oIC2+I), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
    return
