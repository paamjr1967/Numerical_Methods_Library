from .._rt import _sign, sqrt
from .d1mach import d1mach
from .xermsg import xermsg

FACT = 100.0
ONE = 1.0
THIRD = 0.33333
THREE = 3.0
TWO = 2.0
ZERO = 0.0

def dpchsw(_DFMAX, _IEXTRM, _D1, _D2, _H, _SLOPE, _IERR):
    """Limits excursion from data for DPCHCS"""
    DFMAX = _DFMAX[0][_DFMAX[1]]
    IEXTRM = _IEXTRM[0][_IEXTRM[1]]
    D1_, oD1 = _D1
    D2_, oD2 = _D2
    H = _H[0][_H[1]]
    SLOPE = _SLOPE[0][_SLOPE[1]]
    IERR_, oIERR = _IERR
    CP = HPHI = LAMBDA = NU = PHI = RADCAL = RHO = SIGMA = SMALL = THAT = 0.0
    _p1 = 0
    while True:
        if _p1 == 0:
            SMALL = FACT*d1mach(([4], 0))
            if D1_[oD1] == ZERO:
                if D2_[oD2] == ZERO:
                    _p1 = 5001
                    continue
                RHO = SLOPE/D2_[oD2]
                if RHO >= THIRD:
                    IERR_[oIERR] = 0
                    return
                THAT = TWO*(THREE*RHO - ONE)/(THREE*(TWO*RHO - ONE))
                PHI = THAT*THAT*((THREE*RHO - ONE)/THREE)
                if IEXTRM != 1:
                    PHI = PHI - RHO
                HPHI = H*abs(PHI)
                if HPHI*abs(D2_[oD2]) > DFMAX:
                    D2_[oD2] = _sign(DFMAX/HPHI, D2_[oD2])
            else:
                RHO = SLOPE/D1_[oD1]
                LAMBDA = -(D2_[oD2]/D1_[oD1])
                if D2_[oD2] == ZERO:
                    if RHO >= THIRD:
                        IERR_[oIERR] = 0
                        return
                    CP = TWO - THREE*RHO
                    NU = ONE - TWO*RHO
                    THAT = ONE/(THREE*NU)
                else:
                    if LAMBDA <= ZERO:
                        _p1 = 5001
                        continue
                    NU = ONE - LAMBDA - TWO*RHO
                    SIGMA = ONE - RHO
                    CP = NU + SIGMA
                    if abs(NU) > SMALL:
                        RADCAL = (NU - (TWO*RHO + ONE))*NU + SIGMA*SIGMA
                        if RADCAL < ZERO:
                            IERR_[oIERR] = -2
                            xermsg((['SLATEC'], 0), (['DPCHSW'], 0), (['NEGATIVE RADICAL'], 0), _IERR, ([1], 0))
                            return
                        THAT = (CP - sqrt(RADCAL))/(THREE*NU)
                    else:
                        THAT = ONE/(TWO*SIGMA)
                PHI = THAT*((NU*THAT - CP)*THAT + ONE)
                if IEXTRM != 1:
                    PHI = PHI - RHO
                HPHI = H*abs(PHI)
                if HPHI*abs(D1_[oD1]) > DFMAX:
                    D1_[oD1] = _sign(DFMAX/HPHI, D1_[oD1])
                    D2_[oD2] = -(LAMBDA*D1_[oD1])
            IERR_[oIERR] = 0
            return
        if _p1 == 5001:
            IERR_[oIERR] = -1
            xermsg((['SLATEC'], 0), (['DPCHSW'], 0), (['D1 AND/OR D2 INVALID'], 0), _IERR, ([1], 0))
            return
        break
