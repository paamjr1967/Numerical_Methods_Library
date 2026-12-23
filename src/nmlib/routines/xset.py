from .._rt import _common, _idiv, _imod, _ipow, _pow, log10
from .i1mach import i1mach
from .xermsg import xermsg

C_XBLK1 = _common('XBLK1', 1)
C_XBLK2 = _common('XBLK2', 7)
C_XBLK3 = _common('XBLK3', 23)
IFLAG_ = [0]
LOG102 = [301, 29, 995, 663, 981, 195, 213, 738, 894, 724, 493, 26, 768, 189, 881, 462, 108, 541, 310, 428]

def xset(_IRAD, _NRADPL, _DZERO, _NBITS, _IERROR):
    """To provide single-precision floating-point arithmetic with an extended exponent range."""
    IRAD = _IRAD[0][_IRAD[1]]
    NRADPL = _NRADPL[0][_NRADPL[1]]
    DZERO = _DZERO[0][_DZERO[1]]
    NBITS = _NBITS[0][_NBITS[1]]
    IERROR_, oIERROR = _IERROR
    DZEROX = 0.0
    IRADX = NRDPLC = IMINEX = IMAXEX = NBITSX = LOG2R = LX = NB = NP1 = IC = II = I = 0
    IT = LG102X = KK = K = 0
    LGTEMP = [0]*20
    _p1 = 0
    while True:
        if _p1 == 0:
            IERROR_[oIERROR] = 0
            if IFLAG_[0] != 0:
                return
            IRADX = IRAD
            NRDPLC = NRADPL
            DZEROX = DZERO
            IMINEX = 0
            IMAXEX = 0
            NBITSX = NBITS
            if IRADX == 0:
                IRADX = i1mach(([10], 0))
            if NRDPLC == 0:
                NRDPLC = i1mach(([11], 0))
            if DZEROX == 0.0:
                IMINEX = i1mach(([12], 0))
            if DZEROX == 0.0:
                IMAXEX = i1mach(([13], 0))
            if NBITSX == 0:
                NBITSX = i1mach(([8], 0))
            if IRADX != 2:
                if IRADX == 4:
                    _p1 = 10
                    continue
                if IRADX == 8:
                    _p1 = 10
                    continue
                if IRADX == 16:
                    _p1 = 10
                    continue
                xermsg((['SLATEC'], 0), (['XSET'], 0), (['IMPROPER VALUE OF IRAD'], 0), ([101], 0), ([1], 0))
                IERROR_[oIERROR] = 101
                return
            _p1 = 10
        if _p1 == 10:
            LOG2R = 0
            if IRADX == 2:
                LOG2R = 1
            if IRADX == 4:
                LOG2R = 2
            if IRADX == 8:
                LOG2R = 3
            if IRADX == 16:
                LOG2R = 4
            C_XBLK1[0] = LOG2R*NRDPLC
            C_XBLK2[0] = float(IRADX)
            C_XBLK2[3] = log10(C_XBLK2[0])
            if DZEROX == 0.0:
                LX = min(_idiv(1 - IMINEX, 2), _idiv(IMAXEX - 1, 2))
            else:
                LX = int(0.5*log10(DZEROX)/C_XBLK2[3])
                LX = LX - 1
            C_XBLK2[5] = 2*LX
            if LX >= 4:
                C_XBLK2[4] = LX
                C_XBLK2[1] = _pow(C_XBLK2[0], C_XBLK2[4])
                C_XBLK2[2] = C_XBLK2[1]*C_XBLK2[1]
                if 15 <= NBITSX and NBITSX <= 63:
                    C_XBLK2[6] = _ipow(2, NBITSX - 1) - C_XBLK2[5]
                    NB = _idiv(NBITSX - 1, 2)
                    C_XBLK3[1] = _ipow(2, NB)
                    if 1 <= NRDPLC*LOG2R and NRDPLC*LOG2R <= 120:
                        C_XBLK3[0] = _idiv(NRDPLC*LOG2R, NB) + 3
                        NP1 = C_XBLK3[0] + 1
                        IC = 0
                        for II in range(1, 21):
                            I = 21 - II
                            IT = LOG2R*LOG102[I-1] + IC
                            IC = _idiv(IT, 1000)
                            LGTEMP[I-1] = _imod(IT, 1000)
                        C_XBLK3[2] = IC
                        _r2 = range(2, NP1 + 1)
                        for I in _r2:
                            LG102X = 0
                            for J in range(1, NB + 1):
                                IC = 0
                                for KK in range(1, 21):
                                    K = 21 - KK
                                    IT = 2*LGTEMP[K-1] + IC
                                    IC = _idiv(IT, 1000)
                                    LGTEMP[K-1] = _imod(IT, 1000)
                                LG102X = 2*LG102X + IC
                            C_XBLK3[I+1] = LG102X
                        else: I = _r2.start + len(_r2)*_r2.step
                        if NRDPLC < C_XBLK2[4]:
                            if 6*C_XBLK2[4] <= C_XBLK2[6]:
                                IFLAG_[0] = 1
                                return
                            xermsg((['SLATEC'], 0), (['XSET'], 0), (['6*L .GT. KMAX'], 0), ([106], 0), ([1], 0))
                            IERROR_[oIERROR] = 106
                            return
                        xermsg((['SLATEC'], 0), (['XSET'], 0), (['NRADPL .GE. L'], 0), ([105], 0), ([1], 0))
                        IERROR_[oIERROR] = 105
                        return
                    xermsg((['SLATEC'], 0), (['XSET'], 0), (['IMPROPER VALUE OF NRADPL'], 0), ([104], 0), ([1], 0))
                    IERROR_[oIERROR] = 104
                    return
                xermsg((['SLATEC'], 0), (['XSET'], 0), (['IMPROPER VALUE OF NBITS'], 0), ([103], 0), ([1], 0))
                IERROR_[oIERROR] = 103
                return
            xermsg((['SLATEC'], 0), (['XSET'], 0), (['IMPROPER VALUE OF DZERO'], 0), ([102], 0), ([1], 0))
            IERROR_[oIERROR] = 102
            return
        break
