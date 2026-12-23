from .._rt import sqrt
from .d1mach import d1mach
from .denorm import denorm

ONE = 1.0
P05 = 0.05
ZERO = 0.0

def dqrfac(_M, _N, _A, _LDA, _PIVOT, _IPVT, _LIPVT, _SIGMA, _ACNORM, _WA):
    """Subsidiary to DNLS1, DNLS1E, DNSQ and DNSQE"""
    M = _M[0][_M[1]]
    N = _N[0][_N[1]]
    LDA = _LDA[0][_LDA[1]]
    PIVOT = _PIVOT[0][_PIVOT[1]]
    LIPVT = _LIPVT[0][_LIPVT[1]]
    I = J = JP1 = K = KMAX = MINMN = 0
    AJNORM = EPSMCH = SUM = TEMP = 0.0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    IPVT_, oIPVT_ = _IPVT
    oIPVT = oIPVT_ - 1
    SIGMA_, oSIGMA_ = _SIGMA
    oSIGMA = oSIGMA_ - 1
    ACNORM_, oACNORM_ = _ACNORM
    oACNORM = oACNORM_ - 1
    WA_, oWA_ = _WA
    oWA = oWA_ - 1
    EPSMCH = d1mach(([4], 0))
    for J in range(1, N + 1):
        ACNORM_[oACNORM+J] = denorm(_M, (A_, oA+J*s1A+1))
        SIGMA_[oSIGMA+J] = ACNORM_[oACNORM+J]
        WA_[oWA+J] = SIGMA_[oSIGMA+J]
        if PIVOT:
            IPVT_[oIPVT+J] = J
    MINMN = min(M, N)
    for J in range(1, MINMN + 1):
        _p1 = 0
        while True:
            if _p1 == 0:
                if PIVOT:
                    KMAX = J
                    _r2 = range(J, N + 1)
                    for K in _r2:
                        if SIGMA_[oSIGMA+K] > SIGMA_[oSIGMA+KMAX]:
                            KMAX = K
                    else: K = _r2.start + len(_r2)*_r2.step
                    if KMAX == J:
                        _p1 = 40
                        continue
                    for I in range(1, M + 1):
                        TEMP = A_[oA+I+J*s1A]
                        A_[oA+I+J*s1A] = A_[oA+I+KMAX*s1A]
                        A_[oA+I+KMAX*s1A] = TEMP
                    SIGMA_[oSIGMA+KMAX] = SIGMA_[oSIGMA+J]
                    WA_[oWA+KMAX] = WA_[oWA+J]
                    K = IPVT_[oIPVT+J]
                    IPVT_[oIPVT+J] = IPVT_[oIPVT+KMAX]
                    IPVT_[oIPVT+KMAX] = K
                _p1 = 40
            if _p1 == 40:
                AJNORM = denorm(([M - J + 1], 0), (A_, oA+J+J*s1A))
                if AJNORM != ZERO:
                    if A_[oA+J+J*s1A] < ZERO:
                        AJNORM = -AJNORM
                    for I in range(J, M + 1):
                        A_[oA+I+J*s1A] = A_[oA+I+J*s1A]/AJNORM
                    A_[oA+J+J*s1A] = A_[oA+J+J*s1A] + ONE
                    JP1 = J + 1
                    if N < JP1:
                        _p1 = 100
                        continue
                    _r3 = range(JP1, N + 1)
                    for K in _r3:
                        SUM = ZERO
                        for I in range(J, M + 1):
                            SUM = SUM + A_[oA+I+J*s1A]*A_[oA+I+K*s1A]
                        TEMP = SUM/A_[oA+J+J*s1A]
                        for I in range(J, M + 1):
                            A_[oA+I+K*s1A] = A_[oA+I+K*s1A] - TEMP*A_[oA+I+J*s1A]
                        if not (not PIVOT or SIGMA_[oSIGMA+K] == ZERO):
                            TEMP = A_[oA+J+K*s1A]/SIGMA_[oSIGMA+K]
                            SIGMA_[oSIGMA+K] = SIGMA_[oSIGMA+K]*sqrt(max(ZERO, ONE - TEMP*TEMP))
                            if P05*(SIGMA_[oSIGMA+K]/WA_[oWA+K])**2 > EPSMCH:
                                continue
                            SIGMA_[oSIGMA+K] = denorm(([M - J], 0), (A_, oA+JP1+K*s1A))
                            WA_[oWA+K] = SIGMA_[oSIGMA+K]
                    else: K = _r3.start + len(_r3)*_r3.step
                _p1 = 100
            if _p1 == 100:
                SIGMA_[oSIGMA+J] = -AJNORM
            break
    return
