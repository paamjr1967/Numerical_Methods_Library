from .._rt import _idiv, _imod, _sign, cos, log, sin, sqrt
from .d1mach import d1mach
from .i1mach import i1mach
from .zabs import zabs
from .zacon import zacon
from .zbknu import zbknu
from .zbunk import zbunk
from .zuoik import zuoik

HPI = 1.5707963267948966

def zbesh(_ZR, _ZI, _FNU, _KODE, _M, _N, _CYR, _CYI, _NZ, _IERR):
    """Compute a sequence of the Hankel functions H(m,a,z) for superscript m=1 or 2, real nonnegative orders a=b, b+1,... where b>0, and nonzero complex argument z.  A scaling option is available to help avoid overflow."""
    ZR = _ZR[0][_ZR[1]]
    ZI = _ZI[0][_ZI[1]]
    FNU = _FNU[0][_FNU[1]]
    KODE = _KODE[0][_KODE[1]]
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    NZ_, oNZ = _NZ
    IERR_, oIERR = _IERR
    NUF_ = [0]
    NW_ = [0]
    AA = ALIM = ALN = ARG = AZ = DIG = ELIM = FMM = FN = FNUL = RHPI = RL = 0.0
    R1M5 = SGN = STR = TOL = UFL = ZNI = ZNR = ZTI = BB = ASCLE = RTOL = ATOL = 0.0
    STI = CSGNR = CSGNI = 0.0
    I = INU = INUH = IR = K = K1 = K2 = MM = MR = NN = 0
    CYR_, oCYR_ = _CYR
    oCYR = oCYR_ - 1
    CYI_, oCYI_ = _CYI
    oCYI = oCYI_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            IERR_[oIERR] = 0
            NZ_[oNZ] = 0
            if ZR == 0.0 and ZI == 0.0:
                IERR_[oIERR] = 1
            if FNU < 0.0:
                IERR_[oIERR] = 1
            if M < 1 or M > 2:
                IERR_[oIERR] = 1
            if KODE < 1 or KODE > 2:
                IERR_[oIERR] = 1
            if N < 1:
                IERR_[oIERR] = 1
            if IERR_[oIERR] != 0:
                return
            NN = N
            TOL = max(d1mach(([4], 0)), 1e-18)
            K1 = i1mach(([15], 0))
            K2 = i1mach(([16], 0))
            R1M5 = d1mach(([5], 0))
            K = min(abs(K1), abs(K2))
            ELIM = 2.303*(K*R1M5 - 3.0)
            K1 = i1mach(([14], 0)) - 1
            AA = R1M5*K1
            DIG = min(AA, 18.0)
            AA = AA*2.303
            ALIM = ELIM + max(-AA, -41.45)
            FNUL = 10.0 + 6.0*(DIG - 3.0)
            RL = 1.2*DIG + 3.0
            FN = FNU + (NN - 1)
            MM = 3 - M - M
            FMM = float(MM)
            ZNR = FMM*ZI
            ZNI = -(FMM*ZR)
            AZ = zabs(_ZR, _ZI)
            AA = 0.5/TOL
            BB = i1mach(([9], 0))*0.5
            AA = min(AA, BB)
            if not AZ > AA:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        if FN > AA:
                            _p1 = 260
                            _j = 260
                            break
                        AA = sqrt(AA)
                        if AZ > AA:
                            IERR_[oIERR] = 3
                        if FN > AA:
                            IERR_[oIERR] = 3
                        UFL = d1mach(([1], 0))*1000.0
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
                                                            _p4 = 70
                                                            continue
                                                        ARG = 0.5*AZ
                                                        ALN = -(FN*log(ARG))
                                                        if ALN > ELIM:
                                                            _p2 = 230
                                                            _j = 230
                                                            break
                                                        _p4 = 70
                                                        continue
                                                    zuoik(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([2], 0), ([NN], 0), _CYR, _CYI, (NUF_, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                                    if NUF_[0] < 0:
                                                        _p2 = 230
                                                        _j = 230
                                                        break
                                                    NZ_[oNZ] = NZ_[oNZ] + NUF_[0]
                                                    NN = NN - NUF_[0]
                                                    if NN == 0:
                                                        _p3 = 140
                                                        _j = 140
                                                        break
                                                _p4 = 70
                                            if _p4 == 70:
                                                if not (ZNR < 0.0 or ZNR == 0.0 and ZNI < 0.0 and M == 2):
                                                    zbknu(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([NN], 0), _CYR, _CYI, _NZ, ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                                    _p3 = 110
                                                    _j = 110
                                                    break
                                                MR = -MM
                                                zacon(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([MR], 0), ([NN], 0), _CYR, _CYI, (NW_, 0), ([RL], 0), ([FNUL], 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                                if NW_[0] < 0:
                                                    _p2 = 240
                                                    _j = 240
                                                    break
                                                NZ_[oNZ] = NW_[0]
                                            break
                                        if _j in (110, 140,):
                                            _j = 0; continue
                                        if _j: break
                                    else:
                                        _p5 = 0
                                        while True:
                                            if _p5 == 0:
                                                MR = 0
                                                if not (ZNR >= 0.0 and (ZNR != 0.0 or ZNI >= 0.0 or M != 2)):
                                                    MR = -MM
                                                    if ZNR != 0.0 or ZNI >= 0.0:
                                                        _p5 = 100
                                                        continue
                                                    ZNR = -ZNR
                                                    ZNI = -ZNI
                                                _p5 = 100
                                            if _p5 == 100:
                                                zbunk(([ZNR], 0), ([ZNI], 0), _FNU, _KODE, ([MR], 0), ([NN], 0), _CYR, _CYI, (NW_, 0), ([TOL], 0), ([ELIM], 0), ([ALIM], 0))
                                                if NW_[0] < 0:
                                                    _p2 = 240
                                                    _j = 240
                                                    break
                                                NZ_[oNZ] = NZ_[oNZ] + NW_[0]
                                            break
                                        if _j: break
                                    _p3 = 110
                                if _p3 == 110:
                                    SGN = _sign(HPI, -FMM)
                                    INU = int(FNU)
                                    INUH = _idiv(INU, 2)
                                    IR = INU - 2*INUH
                                    ARG = (FNU - (INU - IR))*SGN
                                    RHPI = 1.0/SGN
                                    CSGNI = RHPI*cos(ARG)
                                    CSGNR = -(RHPI*sin(ARG))
                                    if _imod(INUH, 2) != 0:
                                        CSGNR = -CSGNR
                                        CSGNI = -CSGNI
                                    ZTI = -FMM
                                    RTOL = 1.0/TOL
                                    ASCLE = UFL*RTOL
                                    for I in range(1, NN + 1):
                                        AA = CYR_[oCYR+I]
                                        BB = CYI_[oCYI+I]
                                        ATOL = 1.0
                                        if not max(abs(AA), abs(BB)) > ASCLE:
                                            AA = AA*RTOL
                                            BB = BB*RTOL
                                            ATOL = TOL
                                        STR = AA*CSGNR - BB*CSGNI
                                        STI = AA*CSGNI + BB*CSGNR
                                        CYR_[oCYR+I] = STR*ATOL
                                        CYI_[oCYI+I] = STI*ATOL
                                        STR = -(CSGNI*ZTI)
                                        CSGNI = CSGNR*ZTI
                                        CSGNR = STR
                                    return
                                if _p3 == 140:
                                    if ZNR < 0.0:
                                        _p2 = 230
                                        _j = 230
                                        break
                                    return
                                break
                            if _j:
                                _j = 0; continue
                        _p2 = 230
                    if _p2 == 230:
                        NZ_[oNZ] = 0
                        IERR_[oIERR] = 2
                        return
                    if _p2 == 240:
                        if NW_[0] == -1:
                            _p2 = 230
                            continue
                        NZ_[oNZ] = 0
                        IERR_[oIERR] = 5
                        return
                    break
                if _j:
                    _j = 0; continue
            _p1 = 260
        if _p1 == 260:
            NZ_[oNZ] = 0
            IERR_[oIERR] = 4
            return
        break
