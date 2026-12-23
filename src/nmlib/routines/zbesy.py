from .._rt import cos, exp, sin
from .d1mach import d1mach
from .i1mach import i1mach
from .zbesh import zbesh

def zbesy(_ZR, _ZI, _FNU, _KODE, _N, _CYR, _CYI, _NZ, _CWRKR, _CWRKI, _IERR):
    """Compute a sequence of the Bessel functions Y(a,z) for complex argument z and real nonnegative orders a=b,b+1, b+2,... where b>0.  A scaling option is available to help avoid overflow."""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    NZ1_ = [0]
    NZ2_ = [0]
    C1I = C1R = C2I = C2R = ELIM = EXI = EXR = EY = HCII = STI = STR = TAY = 0.0
    ASCLE = RTOL = ATOL = AA = BB = TOL = R1M5 = 0.0
    I = K = K1 = K2 = 0
    CYR_, oCYR_ = _CYR
    oCYR = oCYR_ - 1
    CYI_, oCYI_ = _CYI
    oCYI = oCYI_ - 1
    CWRKR_, oCWRKR_ = _CWRKR
    oCWRKR = oCWRKR_ - 1
    CWRKI_, oCWRKI_ = _CWRKI
    oCWRKI = oCWRKI_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            NZ_[oNZ] = 0
            if ZR == 0.0 and ZI == 0.0:
                IERR_[oIERR] = 1
            if FNU < 0.0:
                IERR_[oIERR] = 1
            if KODE < 1 or KODE > 2:
                IERR_[oIERR] = 1
            if N < 1:
                IERR_[oIERR] = 1
            if IERR_[oIERR] != 0:
                return
            HCII = 0.5
            zbesh(_ZR, _ZI, _FNU, _KODE, ([1], 0), _N, _CYR, _CYI, (NZ1_, 0), _IERR)
            if IERR_[oIERR] != 0 and IERR_[oIERR] != 3:
                NZ_[oNZ] = 0
                return
            zbesh(_ZR, _ZI, _FNU, _KODE, ([2], 0), _N, _CWRKR, _CWRKI, (NZ2_, 0), _IERR)
            if IERR_[oIERR] != 0 and IERR_[oIERR] != 3:
                NZ_[oNZ] = 0
                return
            NZ_[oNZ] = min(NZ1_[0], NZ2_[0])
            if KODE != 2:
                for I in range(1, N + 1):
                    STR = CWRKR_[oCWRKR+I] - CYR_[oCYR+I]
                    STI = CWRKI_[oCWRKI+I] - CYI_[oCYI+I]
                    CYR_[oCYR+I] = -(STI*HCII)
                    CYI_[oCYI+I] = STR*HCII
                return
            TOL = max(d1mach(([4], 0)), 1e-18)
            K1 = i1mach(([15], 0))
            K2 = i1mach(([16], 0))
            K = min(abs(K1), abs(K2))
            R1M5 = d1mach(([5], 0))
            ELIM = 2.303*(K*R1M5 - 3.0)
            EXR = cos(ZR)
            EXI = sin(ZR)
            EY = 0.0
            TAY = abs(ZI + ZI)
            if TAY < ELIM:
                EY = exp(-TAY)
            if ZI < 0.0:
                _p1 = 90
                continue
            C1R = EXR*EY
            C1I = EXI*EY
            C2R = EXR
            C2I = -EXI
            _p1 = 70
        if _p1 == 70:
            NZ_[oNZ] = 0
            RTOL = 1.0/TOL
            ASCLE = d1mach(([1], 0))*RTOL*1000.0
            for I in range(1, N + 1):
                AA = CWRKR_[oCWRKR+I]
                BB = CWRKI_[oCWRKI+I]
                ATOL = 1.0
                if not max(abs(AA), abs(BB)) > ASCLE:
                    AA = AA*RTOL
                    BB = BB*RTOL
                    ATOL = TOL
                STR = (AA*C2R - BB*C2I)*ATOL
                STI = (AA*C2I + BB*C2R)*ATOL
                AA = CYR_[oCYR+I]
                BB = CYI_[oCYI+I]
                ATOL = 1.0
                if not max(abs(AA), abs(BB)) > ASCLE:
                    AA = AA*RTOL
                    BB = BB*RTOL
                    ATOL = TOL
                STR = STR - (AA*C1R - BB*C1I)*ATOL
                STI = STI - (AA*C1I + BB*C1R)*ATOL
                CYR_[oCYR+I] = -(STI*HCII)
                CYI_[oCYI+I] = STR*HCII
                if STR == 0.0 and STI == 0.0 and EY == 0.0:
                    NZ_[oNZ] = NZ_[oNZ] + 1
            return
        if _p1 == 90:
            C1R = EXR
            C1I = EXI
            C2R = EXR*EY
            C2I = -(EXI*EY)
            _p1 = 70
            continue
        break
