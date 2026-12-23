from .._rt import log, sqrt
from .cacon import cacon
from .cbknu import cbknu
from .cbunk import cbunk
from .cuoik import cuoik
from .i1mach import i1mach
from .r1mach import r1mach

def cbesk(_Z, _FNU, _KODE, _N, _CY, _NZ, _IERR):
    """Compute a sequence of the Bessel functions K(a,z) for complex argument z and real nonnegative orders a=b,b+1, b+2,... where b>0.  A scaling option is available to help avoid overflow."""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    NUF_ = [0]
    NW_ = [0]
    AA = ALIM = ALN = ARG = AZ = DIG = ELIM = FN = FNUL = RL = R1M5 = TOL = 0.0
    UFL = XX = YY = BB = 0.0
    K = K1 = K2 = MR = NN = 0
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            NZ_[oNZ] = 0
            XX = Z.real
            YY = Z.imag
            if YY == 0.0 and XX == 0.0:
                IERR_[oIERR] = 1
            if FNU < 0.0:
                IERR_[oIERR] = 1
            if KODE < 1 or KODE > 2:
                IERR_[oIERR] = 1
            if N < 1:
                IERR_[oIERR] = 1
            if IERR_[oIERR] != 0:
                return
            NN = N
            TOL = max(r1mach(([4], 0)), 1e-18)
            K1 = i1mach(([12], 0))
            K2 = i1mach(([13], 0))
            R1M5 = r1mach(([5], 0))
            K = min(abs(K1), abs(K2))
            ELIM = 2.303*(K*R1M5 - 3.0)
            K1 = i1mach(([11], 0)) - 1
            AA = R1M5*K1
            DIG = min(AA, 18.0)
            AA = AA*2.303
            ALIM = ELIM + max(-AA, -41.45)
            FNUL = 10.0 + 6.0*(DIG - 3.0)
            RL = 1.2*DIG + 3.0
            AZ = abs(Z)
            FN = FNU + (NN - 1)
            AA = 0.5/TOL
            BB = i1mach(([9], 0))*0.5
            AA = min(AA, BB)
            if not AZ > AA:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if FN > AA:
                            _p1 = 210
                            _j = 210
                            break
                        AA = sqrt(AA)
                        if AZ > AA:
                            IERR_[oIERR] = 3
                        if FN > AA:
                            IERR_[oIERR] = 3
                        UFL = r1mach(([1], 0))*1000.0
                        if not AZ < UFL:
                            _p3 = 0
                            while True:
                                if _p3 == 0:
                                    if not FNU > FNUL:
                                        _p4 = 0
                                        while True:
                                            if _p4 == 0:
                                                if not FN <= 1.0:
                                                    if not FN > 2.0:
                                                        if AZ > TOL:
                                                            _p4 = 60
                                                            continue
                                                        ARG = 0.5*AZ
                                                        ALN = -(FN*log(ARG))
                                                        if ALN > ELIM:
                                                            _p2 = 180
                                                            _j = 180
                                                            break
                                                        _p4 = 60
                                                        continue
                                                    cuoik(_Z, _FNU, _KODE, ([2], 0), ([NN], 0), _CY, (NUF_, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                                    if NUF_[0] < 0:
                                                        _p2 = 180
                                                        _j = 180
                                                        break
                                                    NZ_[oNZ] = NZ_[oNZ] + NUF_[0]
                                                    NN = NN - NUF_[0]
                                                    if NN == 0:
                                                        _p3 = 100
                                                        _j = 100
                                                        break
                                                _p4 = 60
                                            if _p4 == 60:
                                                if not XX < 0.0:
                                                    cbknu(_Z, _FNU, _KODE, ([NN], 0), _CY, (NW_, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                                    if NW_[0] < 0:
                                                        _p2 = 200
                                                        _j = 200
                                                        break
                                                    NZ_[oNZ] = NW_[0]
                                                    return
                                                if NZ_[oNZ] != 0:
                                                    _p2 = 180
                                                    _j = 180
                                                    break
                                                MR = 1
                                                if YY < 0.0:
                                                    MR = -1
                                                cacon(_Z, _FNU, _KODE, ([MR], 0), ([NN], 0), _CY, (NW_, 0), ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                                if NW_[0] < 0:
                                                    _p2 = 200
                                                    _j = 200
                                                    break
                                                NZ_[oNZ] = NW_[0]
                                                return
                                            break
                                        if _j in (100,):
                                            _j = 0; continue
                                        if _j: break
                                    MR = 0
                                    if not XX >= 0.0:
                                        MR = 1
                                        if YY < 0.0:
                                            MR = -1
                                    cbunk(_Z, _FNU, _KODE, ([MR], 0), ([NN], 0), _CY, (NW_, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                    if NW_[0] < 0:
                                        _p2 = 200
                                        _j = 200
                                        break
                                    NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                                    return
                                if _p3 == 100:
                                    if XX < 0.0:
                                        _p2 = 180
                                        _j = 180
                                        break
                                    return
                                break
                            if _j:
                                _j = 0; continue
                        _p2 = 180
                    if _p2 == 180:
                        NZ_[oNZ] = 0
                        IERR_[oIERR] = 2
                        return
                    if _p2 == 200:
                        if NW_[0] == -1:
                            _p2 = 180
                            continue
                        NZ_[oNZ] = 0
                        IERR_[oIERR] = 5
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 210
        if _p1 == 210:
            NZ_[oNZ] = 0
            IERR_[oIERR] = 4
            return
        break
