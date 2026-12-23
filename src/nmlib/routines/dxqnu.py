from .dxadd import dxadd
from .dxadj import dxadj
from .dxpqnu import dxpqnu

def dxqnu(_NU1, _NU2, _MU1, _THETA, _X, _SX, _ID, _PQA, _IPQA, _IERROR):
    """To compute the values of Legendre functions for DXLEGF. Method: backward nu-wise recurrence for Q(MU,NU,X) for fixed mu to obtain Q(MU1,NU1,X), Q(MU1,NU1+1,X), ..., Q(MU1,NU2,X)."""
    NU1 = _NU1[0][_NU1[1]]
    NU2 = _NU2[0][_NU2[1]]
    MU1 = _MU1[0][_MU1[1]]
    THETA = _THETA[0][_THETA[1]]
    X = _X[0][_X[1]]
    SX = _SX[0][_SX[1]]
    ID = _ID[0][_ID[1]]
    IERROR_, oIERROR = _IERROR
    PQ_ = [0.0]
    MU_ = [0]
    IPQ_ = [0]
    DMU = NU = PQ1 = PQ2 = X1 = X2 = PQL1 = PQL2 = 0.0
    K = IPQ2 = IPQL2 = IPQ1 = IPQL1 = 0
    PQA_, oPQA_ = _PQA
    oPQA = oPQA_ - 1
    IPQA_, oIPQA_ = _IPQA
    oIPQA = oIPQA_ - 1
    IERROR_[oIERROR] = 0
    K = 0
    PQ2 = 0.0
    IPQ2 = 0
    PQL2 = 0.0
    IPQL2 = 0
    if MU1 != 1:
        MU_[0] = 0
        dxpqnu(_NU1, _NU2, (MU_, 0), _THETA, _ID, _PQA, _IPQA, _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        if MU1 == 0:
            return
        K = int(NU2 - NU1 + 1.5)
        PQ2 = PQA_[oPQA+K]
        IPQ2 = IPQA_[oIPQA+K]
        PQL2 = PQA_[oPQA+K-1]
        IPQL2 = IPQA_[oIPQA+K-1]
    MU_[0] = 1
    dxpqnu(_NU1, _NU2, (MU_, 0), _THETA, _ID, _PQA, _IPQA, _IERROR)
    if IERROR_[oIERROR] != 0:
        return
    if MU1 == 1:
        return
    NU = NU2
    PQ1 = PQA_[oPQA+K]
    IPQ1 = IPQA_[oIPQA+K]
    PQL1 = PQA_[oPQA+K-1]
    IPQL1 = IPQA_[oIPQA+K-1]
    while True:
        MU_[0] = 1
        DMU = 1.0
        while True:
            X1 = -(2.0*DMU*X*SX*PQ1)
            X2 = (NU + DMU)*(NU - DMU + 1.0)*PQ2
            dxadd(([X1], 0), ([IPQ1], 0), ([-X2], 0), ([IPQ2], 0), (PQ_, 0), (IPQ_, 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            dxadj((PQ_, 0), (IPQ_, 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            PQ2 = PQ1
            IPQ2 = IPQ1
            PQ1 = PQ_[0]
            IPQ1 = IPQ_[0]
            MU_[0] = MU_[0] + 1
            DMU = DMU + 1.0
            if MU_[0] < MU1:
                continue
            break
        PQA_[oPQA+K] = PQ_[0]
        IPQA_[oIPQA+K] = IPQ_[0]
        if K == 1:
            return
        if not NU < NU2:
            NU = NU - 1.0
            PQ2 = PQL2
            IPQ2 = IPQL2
            PQ1 = PQL1
            IPQ1 = IPQL1
            K = K - 1
            continue
        break
    PQ1 = PQA_[oPQA+K]
    IPQ1 = IPQA_[oIPQA+K]
    PQ2 = PQA_[oPQA+K+1]
    IPQ2 = IPQA_[oIPQA+K+1]
    while True:
        if NU <= NU1:
            return
        K = K - 1
        X1 = (2.0*NU + 1.0)*X*PQ1/(NU + DMU)
        X2 = -((NU - DMU + 1.0)*PQ2/(NU + DMU))
        dxadd(([X1], 0), ([IPQ1], 0), ([X2], 0), ([IPQ2], 0), (PQ_, 0), (IPQ_, 0), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        dxadj((PQ_, 0), (IPQ_, 0), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        PQ2 = PQ1
        IPQ2 = IPQ1
        PQ1 = PQ_[0]
        IPQ1 = IPQ_[0]
        PQA_[oPQA+K] = PQ_[0]
        IPQA_[oIPQA+K] = IPQ_[0]
        NU = NU - 1.0
        continue
