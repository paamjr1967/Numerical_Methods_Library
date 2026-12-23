from .denorm import denorm
from .dfdjc3 import dfdjc3
from .dqrfac import dqrfac
from .dwupdt import dwupdt
from .xermsg import xermsg

ONE = 1.0
ZERO = 0.0

def dcov(_FCN, _IOPT, _M, _N, _X, _FVEC, _R, _LDR, _INFO, _WA1, _WA2, _WA3, _WA4):
    """Calculate the covariance matrix for a nonlinear data fitting problem.  It is intended to be used after a successful return from either DNLS1 or DNLS1E."""
    IOPT = _IOPT[0][_IOPT[1]]
    M_, oM = _M
    N_, oN = _N
    LDR_, oLDR = _LDR
    INFO_, oINFO = _INFO
    IDUM_ = [0]
    IFLAG_ = [0]
    NROW_ = [0]
    TEMP_ = [0.0]
    I = J = K = KP1 = NM1 = 0
    SIGMA = 0.0
    SING = False
    X_, oX_ = _X
    oX = oX_ - 1
    FVEC_, oFVEC_ = _FVEC
    oFVEC = oFVEC_ - 1
    R_, oR_ = _R
    s1R = LDR_[oLDR]
    oR = oR_ - s1R - 1
    WA1_, oWA1_ = _WA1
    oWA1 = oWA1_ - 1
    WA2_, oWA2_ = _WA2
    oWA2 = oWA2_ - 1
    WA3_, oWA3_ = _WA3
    oWA3 = oWA3_ - 1
    WA4_, oWA4_ = _WA4
    oWA4 = oWA4_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            SING = False
            IFLAG_[0] = 0
            if not (M_[oM] <= 0 or N_[oN] <= 0):
                IFLAG_[0] = 1
                _FCN((IFLAG_, 0), _M, _N, _X, _FVEC, _R, _LDR)
                if IFLAG_[0] < 0:
                    _p1 = 300
                    continue
                TEMP_[0] = denorm(_M, _FVEC)
                SIGMA = ONE
                if M_[oM] != N_[oN]:
                    SIGMA = TEMP_[0]*TEMP_[0]/(M_[oM] - N_[oN])
                if IOPT != 3:
                    if IOPT != 1:
                        IFLAG_[0] = 2
                        _FCN((IFLAG_, 0), _M, _N, _X, _FVEC, _R, _LDR)
                    else:
                        dfdjc3(_FCN, _M, _N, _X, _FVEC, _R, _LDR, (IFLAG_, 0), ([ZERO], 0), _WA4)
                    if IFLAG_[0] < 0:
                        _p1 = 300
                        continue
                    dqrfac(_M, _N, _R, _LDR, ([False], 0), (IDUM_, 0), ([1], 0), _WA1, _WA1, _WA1)
                    for I in range(1, N_[oN] + 1):
                        R_[oR+I+I*s1R] = WA1_[oWA1+I]
                else:
                    for J in range(1, N_[oN] + 1):
                        WA2_[oWA2+J] = ZERO
                        for I in range(1, N_[oN] + 1):
                            R_[oR+I+J*s1R] = ZERO
                    IFLAG_[0] = 3
                    for I in range(1, M_[oM] + 1):
                        NROW_[0] = I
                        _FCN((IFLAG_, 0), _M, _N, _X, _FVEC, _WA1, (NROW_, 0))
                        if IFLAG_[0] < 0:
                            _p1 = 300
                            _j = 300
                            break
                        TEMP_[0] = FVEC_[oFVEC+I]
                        dwupdt(_N, _R, _LDR, _WA1, _WA2, (TEMP_, 0), _WA3, _WA4)
                    if _j:
                        _j = 0; continue
                for I in range(1, N_[oN] + 1):
                    if R_[oR+I+I*s1R] == ZERO:
                        SING = True
                if SING:
                    _p1 = 300
                    continue
                if N_[oN] != 1:
                    NM1 = N_[oN] - 1
                    for K in range(1, NM1 + 1):
                        for I in range(1, N_[oN] + 1):
                            WA1_[oWA1+I] = ZERO
                        WA1_[oWA1+K] = ONE
                        R_[oR+K+K*s1R] = WA1_[oWA1+K]/R_[oR+K+K*s1R]
                        KP1 = K + 1
                        for I in range(KP1, N_[oN] + 1):
                            for J in range(I, N_[oN] + 1):
                                WA1_[oWA1+J] = WA1_[oWA1+J] - R_[oR+K+(I - 1)*s1R]*R_[oR+I+J*s1R-1]
                            R_[oR+K+I*s1R] = WA1_[oWA1+I]/R_[oR+I+I*s1R]
                R_[oR+N_[oN]+N_[oN]*s1R] = ONE/R_[oR+N_[oN]+N_[oN]*s1R]
                for I in range(1, N_[oN] + 1):
                    for J in range(I, N_[oN] + 1):
                        TEMP_[0] = ZERO
                        for K in range(J, N_[oN] + 1):
                            TEMP_[0] = TEMP_[0] + R_[oR+I+K*s1R]*R_[oR+J+K*s1R]
                        R_[oR+I+J*s1R] = TEMP_[0]*SIGMA
                INFO_[oINFO] = 1
            _p1 = 300
        if _p1 == 300:
            if M_[oM] <= 0 or N_[oN] <= 0:
                INFO_[oINFO] = 0
            if IFLAG_[0] < 0:
                INFO_[oINFO] = IFLAG_[0]
            if SING:
                INFO_[oINFO] = 2
            if INFO_[oINFO] < 0:
                xermsg((['SLATEC'], 0), (['DCOV'], 0), (['EXECUTION TERMINATED BECAUSE USER SET IFLAG NEGATIVE.'], 0), ([1], 0), ([1], 0))
            if INFO_[oINFO] == 0:
                xermsg((['SLATEC'], 0), (['DCOV'], 0), (['INVALID INPUT PARAMETER.'], 0), ([2], 0), ([1], 0))
            if INFO_[oINFO] == 2:
                xermsg((['SLATEC'], 0), (['DCOV'], 0), (['SINGULAR JACOBIAN MATRIX, COVARIANCE MATRIX CANNOT BE ' + 'CALCULATED.'], 0), ([1], 0), ([1], 0))
            return
        break
