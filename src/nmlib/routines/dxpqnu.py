from .._rt import _common, _fmod, _idiv, cos, log, sin, tan
from .dxadd import dxadd
from .dxadj import dxadj
from .dxpsi import dxpsi

C_DXBLK1 = _common('DXBLK1', 1)

def dxpqnu(_NU1, _NU2, _MU, _THETA, _ID, _PQA, _IPQA, _IERROR):
    """To compute the values of Legendre functions for DXLEGF. This subroutine calculates initial values of P or Q using power series, then performs forward nu-wise recurrence to obtain P(-MU,NU,X), Q(0,NU,X), or Q(1,NU,X). The nu-wise recurrence is stable for P for all mu and for Q for mu=0,1."""
    NU1 = _NU1[0][_NU1[1]]
    NU2 = _NU2[0][_NU2[1]]
    MU_, oMU = _MU
    THETA = _THETA[0][_THETA[1]]
    ID = _ID[0][_ID[1]]
    IERROR_, oIERROR = _IERROR
    A_ = [0.0]
    PQ_ = [0.0]
    X1_ = [0.0]
    FACTMU_ = [0.0]
    IPQ_ = [0]
    IF_ = [0]
    IA_ = [0]
    NU = R = W = X = X2 = XS = Y = Z = DI = DMU = PQ1 = PQ2 = 0.0
    FLOK = 0.0
    J0 = IPSIK = IPSIX = K = I = J = IPQ1 = IX1 = IXS = IPQ2 = 0
    PQA_, oPQA_ = _PQA
    oPQA = oPQA_ - 1
    IPQA_, oIPQA_ = _IPQA
    oIPQA = oIPQA_ - 1
    _j = 0
    IERROR_[oIERROR] = 0
    J0 = C_DXBLK1[0]
    IPSIK = 1 + _idiv(C_DXBLK1[0], 10)
    IPSIX = 5*IPSIK
    IPQ_[0] = 0
    NU = _fmod(NU1, 1.0)
    if NU >= 0.5:
        NU = NU - 1.0
    if ID != 2 and NU > -0.5:
        NU = NU - 1.0
    K = MU_[oMU]
    DMU = float(MU_[oMU])
    if not MU_[oMU] <= 0:
        FACTMU_[0] = 1.0
        IF_[0] = 0
        for I in range(1, K + 1):
            FACTMU_[0] = FACTMU_[0]*I
            dxadj((FACTMU_, 0), (IF_, 0), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
    if K == 0:
        FACTMU_[0] = 1.0
    if K == 0:
        IF_[0] = 0
    X = cos(THETA)
    Y = sin(THETA/2.0)**2
    R = tan(THETA/2.0)
    PQ2 = 0.0
    for J in range(1, 3):
        _p1 = 0
        while True:
            if _p1 == 0:
                IPQ1 = 0
                if ID != 2:
                    _p2 = 0
                    while True:
                        if _p2 == 0:
                            IPQ_[0] = 0
                            PQ_[0] = 1.0
                            A_[0] = 1.0
                            IA_[0] = 0
                            for I in range(2, J0 + 1):
                                DI = float(I)
                                A_[0] = A_[0]*Y*(DI - 2.0 - NU)*(DI - 1.0 + NU)/((DI - 1.0 + DMU)*(DI - 1.0))
                                dxadj((A_, 0), (IA_, 0), _IERROR)
                                if IERROR_[oIERROR] != 0:
                                    return
                                if A_[0] == 0.0:
                                    _p2 = 66
                                    _j = 66
                                    break
                                dxadd((PQ_, 0), (IPQ_, 0), (A_, 0), (IA_, 0), (PQ_, 0), (IPQ_, 0), _IERROR)
                                if IERROR_[oIERROR] != 0:
                                    return
                            if _j:
                                _j = 0; continue
                            _p2 = 66
                        if _p2 == 66:
                            if MU_[oMU] <= 0:
                                _p1 = 90
                                _j = 90
                                break
                            X2 = R
                            X1_[0] = PQ_[0]
                            K = MU_[oMU]
                            for I in range(1, K + 1):
                                X1_[0] = X1_[0]*X2
                                dxadj((X1_, 0), (IPQ_, 0), _IERROR)
                            if IERROR_[oIERROR] != 0:
                                return
                            PQ_[0] = X1_[0]/FACTMU_[0]
                            IPQ_[0] = IPQ_[0] - IF_[0]
                            dxadj((PQ_, 0), (IPQ_, 0), _IERROR)
                            if IERROR_[oIERROR] != 0:
                                return
                        break
                    if _j:
                        _j = 0; continue
                else:
                    Z = -log(R)
                    W = dxpsi(([NU + 1.0], 0), ([IPSIK], 0), ([IPSIX], 0))
                    XS = 1.0/sin(THETA)
                    PQ_[0] = 0.0
                    IPQ_[0] = 0
                    IA_[0] = 0
                    A_[0] = 1.0
                    _r3 = range(1, J0 + 1)
                    for K in _r3:
                        FLOK = float(K)
                        if K != 1:
                            A_[0] = A_[0]*Y*(FLOK - 2.0 - NU)*(FLOK - 1.0 + NU)/((FLOK - 1.0 + DMU)*(FLOK - 1.0))
                            dxadj((A_, 0), (IA_, 0), _IERROR)
                            if IERROR_[oIERROR] != 0:
                                return
                        if not MU_[oMU] >= 1:
                            X1_[0] = (dxpsi(([FLOK], 0), ([IPSIK], 0), ([IPSIX], 0)) - W + Z)*A_[0]
                            IX1 = IA_[0]
                            dxadd((PQ_, 0), (IPQ_, 0), (X1_, 0), ([IX1], 0), (PQ_, 0), (IPQ_, 0), _IERROR)
                            if IERROR_[oIERROR] != 0:
                                return
                        else:
                            X1_[0] = (NU*(NU + 1.0)*(Z - W + dxpsi(([FLOK], 0), ([IPSIK], 0), ([IPSIX], 0))) + (NU - FLOK + 1.0)*(NU + FLOK)/(2.0*FLOK))*A_[0]
                            IX1 = IA_[0]
                            dxadd((PQ_, 0), (IPQ_, 0), (X1_, 0), ([IX1], 0), (PQ_, 0), (IPQ_, 0), _IERROR)
                            if IERROR_[oIERROR] != 0:
                                return
                    else: K = _r3.start + len(_r3)*_r3.step
                    if MU_[oMU] >= 1:
                        PQ_[0] = -(R*PQ_[0])
                    IXS = 0
                    if MU_[oMU] >= 1:
                        dxadd((PQ_, 0), (IPQ_, 0), ([-XS], 0), ([IXS], 0), (PQ_, 0), (IPQ_, 0), _IERROR)
                    if IERROR_[oIERROR] != 0:
                        return
                    if J == 2:
                        MU_[oMU] = -MU_[oMU]
                    if J == 2:
                        DMU = -DMU
                _p1 = 90
            if _p1 == 90:
                if J == 1:
                    PQ2 = PQ_[0]
                if J == 1:
                    IPQ2 = IPQ_[0]
                NU = NU + 1.0
            break
    K = 0
    if not NU - 1.5 < NU1:
        K = K + 1
        PQA_[oPQA+K] = PQ2
        IPQA_[oIPQA+K] = IPQ2
        if NU > NU2 + 0.5:
            return
    while True:
        PQ1 = PQ_[0]
        IPQ1 = IPQ_[0]
        if not NU < NU1 + 0.5:
            K = K + 1
            PQA_[oPQA+K] = PQ_[0]
            IPQA_[oIPQA+K] = IPQ_[0]
            if NU > NU2 + 0.5:
                return
        X1_[0] = (2.0*NU - 1.0)/(NU + DMU)*X*PQ1
        X2 = (NU - 1.0 - DMU)/(NU + DMU)*PQ2
        dxadd((X1_, 0), ([IPQ1], 0), ([-X2], 0), ([IPQ2], 0), (PQ_, 0), (IPQ_, 0), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        dxadj((PQ_, 0), (IPQ_, 0), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        NU = NU + 1.0
        PQ2 = PQ1
        IPQ2 = IPQ1
        continue
