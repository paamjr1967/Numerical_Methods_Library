from .._rt import _fmod, _ipow
from .dxadj import dxadj

def dxpmup(_NU1, _NU2, _MU1, _MU2, _PQA, _IPQA, _IERROR):
    """To compute the values of Legendre functions for DXLEGF. This subroutine transforms an array of Legendre functions of the first kind of negative order stored in array PQA into Legendre functions of the first kind of positive order stored in array PQA. The original array is destroyed."""
    NU1 = _NU1[0][_NU1[1]]
    NU2 = _NU2[0][_NU2[1]]
    MU1 = _MU1[0][_MU1[1]]
    MU2 = _MU2[0][_MU2[1]]
    IERROR_, oIERROR = _IERROR
    PROD_ = [0.0]
    IPROD_ = [0]
    DMU = NU = 0.0
    MU = N = J = K = L = I = 0
    PQA_, oPQA_ = _PQA
    oPQA = oPQA_ - 1
    IPQA_, oIPQA_ = _IPQA
    oIPQA = oIPQA_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            NU = NU1
            MU = MU1
            DMU = float(MU)
            N = int(NU2 - NU1 + 0.1) + (MU2 - MU1) + 1
            J = 1
            if _fmod(NU, 1.0) == 0.0:
                while True:
                    if DMU < NU + 1.0:
                        _p1 = 210
                        _j = 210
                        break
                    PQA_[oPQA+J] = 0.0
                    IPQA_[oIPQA+J] = 0
                    J = J + 1
                    if J > N:
                        return
                    if NU2 - NU1 > 0.5:
                        NU = NU + 1.0
                    if MU2 > MU1:
                        MU = MU + 1
                    continue
                if _j:
                    _j = 0; continue
            _p1 = 210
        if _p1 == 210:
            PROD_[0] = 1.0
            IPROD_[0] = 0
            K = 2*MU
            if K != 0:
                for L in range(1, K + 1):
                    PROD_[0] = PROD_[0]*(DMU - NU - L)
                    dxadj((PROD_, 0), (IPROD_, 0), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
            for I in range(J, N + 1):
                if MU != 0:
                    PQA_[oPQA+I] = PQA_[oPQA+I]*PROD_[0]*_ipow(-1, MU)
                    IPQA_[oIPQA+I] = IPQA_[oIPQA+I] + IPROD_[0]
                    dxadj((PQA_, oPQA+I), (IPQA_, oIPQA+I), _IERROR)
                    if IERROR_[oIERROR] != 0:
                        return
                if not NU2 - NU1 > 0.5:
                    PROD_[0] = (DMU - NU)*PROD_[0]*(-DMU - NU - 1.0)
                    dxadj((PROD_, 0), (IPROD_, 0), _IERROR)
                    if IERROR_[oIERROR] != 0:
                        return
                    MU = MU + 1
                    DMU = DMU + 1.0
                else:
                    PROD_[0] = PROD_[0]*(-DMU - NU - 1.0)/(DMU - NU - 1.0)
                    dxadj((PROD_, 0), (IPROD_, 0), _IERROR)
                    if IERROR_[oIERROR] != 0:
                        return
                    NU = NU + 1.0
            return
        break
