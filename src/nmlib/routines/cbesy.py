from .._rt import cos, exp, sin
from .cbesh import cbesh
from .i1mach import i1mach
from .r1mach import r1mach

def cbesy(_Z, _FNU, _KODE, _N, _CY, _NZ, _CWRK, _IERR):
    """Compute a sequence of the Bessel functions Y(a,z) for complex argument z and real nonnegative orders a=b,b+1, b+2,... where b>0.  A scaling option is available to help avoid overflow."""
    Z = _Z[0][_Z[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    NZ1_ = [0]
    NZ2_ = [0]
    C1 = C2 = EX = HCI = ZU = ZV = complex(0.0, 0.0)
    ELIM = EY = R1 = R2 = TAY = XX = YY = R1M5 = ASCLE = RTOL = ATOL = TOL = 0.0
    AA = BB = 0.0
    I = K = K1 = K2 = 0
    CY_, oCY_ = _CY
    oCY = oCY_ - 1
    CWRK_, oCWRK_ = _CWRK
    oCWRK = oCWRK_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            XX = Z.real
            YY = Z.imag
            IERR_[oIERR] = 0
            NZ_[oNZ] = 0
            if XX == 0.0 and YY == 0.0:
                IERR_[oIERR] = 1
            if FNU < 0.0:
                IERR_[oIERR] = 1
            if KODE < 1 or KODE > 2:
                IERR_[oIERR] = 1
            if N < 1:
                IERR_[oIERR] = 1
            if IERR_[oIERR] != 0:
                return
            HCI = complex(0.0, 0.5)
            cbesh(_Z, _FNU, _KODE, ([1], 0), _N, _CY, (NZ1_, 0), _IERR)
            if IERR_[oIERR] != 0 and IERR_[oIERR] != 3:
                NZ_[oNZ] = 0
                return
            cbesh(_Z, _FNU, _KODE, ([2], 0), _N, _CWRK, (NZ2_, 0), _IERR)
            if IERR_[oIERR] != 0 and IERR_[oIERR] != 3:
                NZ_[oNZ] = 0
                return
            NZ_[oNZ] = min(NZ1_[0], NZ2_[0])
            if KODE != 2:
                for I in range(1, N + 1):
                    CY_[oCY+I] = HCI*(CWRK_[oCWRK+I] - CY_[oCY+I])
                return
            TOL = max(r1mach(([4], 0)), 1e-18)
            K1 = i1mach(([12], 0))
            K2 = i1mach(([13], 0))
            K = min(abs(K1), abs(K2))
            R1M5 = r1mach(([5], 0))
            ELIM = 2.303*(K*R1M5 - 3.0)
            R1 = cos(XX)
            R2 = sin(XX)
            EX = complex(R1, R2)
            EY = 0.0
            TAY = abs(YY + YY)
            if TAY < ELIM:
                EY = exp(-TAY)
            if YY < 0.0:
                _p1 = 90
                continue
            C1 = EX*complex(EY, 0.0)
            C2 = EX.conjugate()
            _p1 = 70
        if _p1 == 70:
            NZ_[oNZ] = 0
            RTOL = 1.0/TOL
            ASCLE = r1mach(([1], 0))*RTOL*1000.0
            for I in range(1, N + 1):
                ZV = CWRK_[oCWRK+I]
                AA = ZV.real
                BB = ZV.imag
                ATOL = 1.0
                if not max(abs(AA), abs(BB)) > ASCLE:
                    ZV = ZV*complex(RTOL, 0.0)
                    ATOL = TOL
                ZV = ZV*C2*HCI
                ZV = ZV*complex(ATOL, 0.0)
                ZU = CY_[oCY+I]
                AA = ZU.real
                BB = ZU.imag
                ATOL = 1.0
                if not max(abs(AA), abs(BB)) > ASCLE:
                    ZU = ZU*complex(RTOL, 0.0)
                    ATOL = TOL
                ZU = ZU*C1*HCI
                ZU = ZU*complex(ATOL, 0.0)
                CY_[oCY+I] = ZV - ZU
                if CY_[oCY+I] == complex(0.0, 0.0) and EY == 0.0:
                    NZ_[oNZ] = NZ_[oNZ] + 1
            return
        if _p1 == 90:
            C1 = EX
            C2 = EX.conjugate()*complex(EY, 0.0)
            _p1 = 70
            continue
        break
