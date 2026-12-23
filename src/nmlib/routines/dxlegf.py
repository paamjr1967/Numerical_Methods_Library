from .._rt import _fmod, atan, cos, sin
from .dxpmu import dxpmu
from .dxpmup import dxpmup
from .dxpnrm import dxpnrm
from .dxpqnu import dxpqnu
from .dxqmu import dxqmu
from .dxqnu import dxqnu
from .dxred import dxred
from .dxset import dxset
from .xermsg import xermsg

def dxlegf(_DNU1, _NUDIFF, _MU1, _MU2, _THETA, _ID, _PQA, _IPQA, _IERROR):
    """Compute normalized Legendre polynomials and associated Legendre functions."""
    DNU1 = _DNU1[0][_DNU1[1]]
    NUDIFF = _NUDIFF[0][_NUDIFF[1]]
    MU1_, oMU1 = _MU1
    MU2_, oMU2 = _MU2
    THETA = _THETA[0][_THETA[1]]
    ID = _ID[0][_ID[1]]
    IERROR_, oIERROR = _IERROR
    DNU2 = SX = X = PI2 = 0.0
    L = I = 0
    PQA_, oPQA_ = _PQA
    oPQA = oPQA_ - 1
    IPQA_, oIPQA_ = _IPQA
    oIPQA = oIPQA_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            dxset(([0], 0), ([0], 0), ([0.0], 0), ([0], 0), _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            PI2 = 2.0*atan(1.0)
            L = MU2_[oMU2] - MU1_[oMU1] + NUDIFF + 1
            for I in range(1, L + 1):
                PQA_[oPQA+I] = 0.0
                IPQA_[oIPQA+I] = 0
            if NUDIFF < 0:
                xermsg((['SLATEC'], 0), (['DXLEGF'], 0), (['DNU1, NUDIFF, MU1, MU2, or ID not valid'], 0), ([210], 0), ([1], 0))
                IERROR_[oIERROR] = 210
                return
            if DNU1 < -0.5:
                xermsg((['SLATEC'], 0), (['DXLEGF'], 0), (['DNU1, NUDIFF, MU1, MU2, or ID not valid'], 0), ([210], 0), ([1], 0))
                IERROR_[oIERROR] = 210
                return
            if MU2_[oMU2] < MU1_[oMU1]:
                xermsg((['SLATEC'], 0), (['DXLEGF'], 0), (['DNU1, NUDIFF, MU1, MU2, or ID not valid'], 0), ([210], 0), ([1], 0))
                IERROR_[oIERROR] = 210
                return
            if MU1_[oMU1] < 0:
                xermsg((['SLATEC'], 0), (['DXLEGF'], 0), (['DNU1, NUDIFF, MU1, MU2, or ID not valid'], 0), ([210], 0), ([1], 0))
                IERROR_[oIERROR] = 210
                return
            if THETA <= 0.0 or THETA > PI2:
                xermsg((['SLATEC'], 0), (['DXLEGF'], 0), (['THETA out of range'], 0), ([211], 0), ([1], 0))
                IERROR_[oIERROR] = 211
                return
            if ID < 1 or ID > 4:
                xermsg((['SLATEC'], 0), (['DXLEGF'], 0), (['DNU1, NUDIFF, MU1, MU2, or ID not valid'], 0), ([210], 0), ([1], 0))
                IERROR_[oIERROR] = 210
                return
            if MU1_[oMU1] != MU2_[oMU2] and NUDIFF > 0:
                xermsg((['SLATEC'], 0), (['DXLEGF'], 0), (['DNU1, NUDIFF, MU1, MU2, or ID not valid'], 0), ([210], 0), ([1], 0))
                IERROR_[oIERROR] = 210
                return
            DNU2 = DNU1 + NUDIFF
            if not (ID == 3 and _fmod(DNU1, 1.0) != 0.0):
                if ID == 4 and _fmod(DNU1, 1.0) != 0.0:
                    xermsg((['SLATEC'], 0), (['DXLEGF'], 0), (['DNU1, NUDIFF, MU1, MU2, or ID not valid'], 0), ([210], 0), ([1], 0))
                    IERROR_[oIERROR] = 210
                    return
                if (ID == 3 or ID == 4) and MU1_[oMU1] > DNU2:
                    return
            X = cos(THETA)
            SX = 1.0/sin(THETA)
            if ID != 2:
                if MU2_[oMU2] - MU1_[oMU1] <= 0:
                    _p1 = 360
                    continue
                dxpmu(_DNU1, ([DNU2], 0), _MU1, _MU2, _THETA, ([X], 0), ([SX], 0), _ID, _PQA, _IPQA, _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                _p1 = 380
                continue
            if MU2_[oMU2] != MU1_[oMU1]:
                dxqmu(_DNU1, ([DNU2], 0), _MU1, _MU2, _THETA, ([X], 0), ([SX], 0), _ID, _PQA, _IPQA, _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
                _p1 = 390
                continue
            dxqnu(_DNU1, ([DNU2], 0), _MU1, _THETA, ([X], 0), ([SX], 0), _ID, _PQA, _IPQA, _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            _p1 = 390
            continue
        if _p1 == 360:
            dxpqnu(_DNU1, ([DNU2], 0), _MU1, _THETA, _ID, _PQA, _IPQA, _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            _p1 = 380
        if _p1 == 380:
            if ID == 3:
                dxpmup(_DNU1, ([DNU2], 0), _MU1, _MU2, _PQA, _IPQA, _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            if ID == 4:
                dxpnrm(_DNU1, ([DNU2], 0), _MU1, _MU2, _PQA, _IPQA, _IERROR)
            if IERROR_[oIERROR] != 0:
                return
            _p1 = 390
        if _p1 == 390:
            for I in range(1, L + 1):
                dxred((PQA_, oPQA+I), (IPQA_, oIPQA+I), _IERROR)
                if IERROR_[oIERROR] != 0:
                    return
            return
        break
