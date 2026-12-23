from .dxadd import dxadd
from .dxadj import dxadj
from .dxpqnu import dxpqnu

def dxpmu(_NU1, _NU2, _MU1, _MU2, _THETA, _X, _SX, _ID, _PQA, _IPQA, _IERROR):
    """To compute the values of Legendre functions for DXLEGF. Method: backward mu-wise recurrence for P(-MU,NU,X) for fixed nu to obtain P(-MU2,NU1,X), P(-(MU2-1),NU1,X), ..., P(-MU1,NU1,X) and store in ascending mu order."""
    NU1 = _NU1[0][_NU1[1]]
    NU2 = _NU2[0][_NU2[1]]
    MU1 = _MU1[0][_MU1[1]]
    MU2_, oMU2 = _MU2
    THETA = _THETA[0][_THETA[1]]
    X = _X[0][_X[1]]
    SX = _SX[0][_SX[1]]
    ID = _ID[0][_ID[1]]
    IERROR_, oIERROR = _IERROR
    MU_ = [0]
    P0 = X1 = X2 = 0.0
    IP0 = N = J = 0
    PQA_, oPQA_ = _PQA
    oPQA = oPQA_ - 1
    IPQA_, oIPQA_ = _IPQA
    oIPQA = oIPQA_ - 1
    IERROR_[oIERROR] = 0
    dxpqnu(_NU1, _NU2, _MU2, _THETA, _ID, _PQA, _IPQA, _IERROR)
    if IERROR_[oIERROR] != 0:
        return
    P0 = PQA_[oPQA+1]
    IP0 = IPQA_[oIPQA+1]
    MU_[0] = MU2_[oMU2] - 1
    dxpqnu(_NU1, _NU2, (MU_, 0), _THETA, _ID, _PQA, _IPQA, _IERROR)
    if IERROR_[oIERROR] != 0:
        return
    N = MU2_[oMU2] - MU1 + 1
    PQA_[oPQA+N] = P0
    IPQA_[oIPQA+N] = IP0
    if N == 1:
        return
    PQA_[oPQA+N-1] = PQA_[oPQA+1]
    IPQA_[oIPQA+N-1] = IPQA_[oIPQA+1]
    if N == 2:
        return
    J = N - 2
    while True:
        X1 = 2.0*MU_[0]*X*SX*PQA_[oPQA+J+1]
        X2 = -((NU1 - MU_[0])*(NU1 + MU_[0] + 1.0)*PQA_[oPQA+J+2])
        dxadd(([X1], 0), (IPQA_, oIPQA+J+1), ([X2], 0), (IPQA_, oIPQA+J+2), (PQA_, oPQA+J), (IPQA_, oIPQA+J), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        dxadj((PQA_, oPQA+J), (IPQA_, oIPQA+J), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        if J == 1:
            return
        J = J - 1
        MU_[0] = MU_[0] - 1
        continue
