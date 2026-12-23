from .._rt import sqrt
from .dxadj import dxadj

def dxpnrm(_NU1, _NU2, _MU1, _MU2, _PQA, _IPQA, _IERROR):
    """To compute the values of Legendre functions for DXLEGF. This subroutine transforms an array of Legendre functions of the first kind of negative order stored in array PQA into normalized Legendre polynomials stored in array PQA. The original array is destroyed."""
    NU1 = _NU1[0][_NU1[1]]
    NU2 = _NU2[0][_NU2[1]]
    MU1 = _MU1[0][_MU1[1]]
    MU2 = _MU2[0][_MU2[1]]
    IERROR_, oIERROR = _IERROR
    PROD_ = [0.0]
    IPROD_ = [0]
    C1 = DMU = NU = 0.0
    L = MU = J = K = I = 0
    PQA_, oPQA_ = _PQA
    oPQA = oPQA_ - 1
    IPQA_, oIPQA_ = _IPQA
    oIPQA = oIPQA_ - 1
    IERROR_[oIERROR] = 0
    L = int(MU2 - MU1 + (NU2 - NU1 + 1.5))
    MU = MU1
    DMU = float(MU1)
    NU = NU1
    J = 1
    while True:
        if not DMU <= NU:
            PQA_[oPQA+J] = 0.0
            IPQA_[oIPQA+J] = 0
            J = J + 1
            if J > L:
                return
            if MU2 > MU1:
                DMU = DMU + 1.0
            if NU2 - NU1 > 0.5:
                NU = NU + 1.0
            continue
        break
    PROD_[0] = 1.0
    IPROD_[0] = 0
    K = 2*MU
    if not K <= 0:
        for I in range(1, K + 1):
            PROD_[0] = PROD_[0]*sqrt(NU + DMU + 1.0 - I)
            dxadj((PROD_, 0), (IPROD_, 0), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
    for I in range(J, L + 1):
        C1 = PROD_[0]*sqrt(NU + 0.5)
        PQA_[oPQA+I] = PQA_[oPQA+I]*C1
        IPQA_[oIPQA+I] = IPQA_[oIPQA+I] + IPROD_[0]
        dxadj((PQA_, oPQA+I), (IPQA_, oIPQA+I), _IERROR)
        if IERROR_[oIERROR] != 0:
            return
        if not NU2 - NU1 > 0.5:
            if not DMU >= NU:
                PROD_[0] = sqrt(NU + DMU + 1.0)*PROD_[0]
                if NU > DMU:
                    PROD_[0] = PROD_[0]*sqrt(NU - DMU)
                dxadj((PROD_, 0), (IPROD_, 0), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                MU = MU + 1
                DMU = DMU + 1.0
                continue
            PROD_[0] = 0.0
            IPROD_[0] = 0
            MU = MU + 1
            DMU = DMU + 1.0
        else:
            PROD_[0] = sqrt(NU + DMU + 1.0)*PROD_[0]
            if NU != DMU - 1.0:
                PROD_[0] = PROD_[0]/sqrt(NU - DMU + 1.0)
            dxadj((PROD_, 0), (IPROD_, 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            NU = NU + 1.0
    return
