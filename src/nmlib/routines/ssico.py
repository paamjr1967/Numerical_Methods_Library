from .._rt import _sign
from .sasum import sasum
from .saxpy import saxpy
from .sdot import sdot
from .sscal import sscal
from .ssifa import ssifa

def ssico(_A, _LDA, _N, _KPVT, _RCOND, _Z):
    """Factor a symmetric matrix by elimination with symmetric pivoting and estimate the condition number of the matrix."""
    LDA = _LDA[0][_LDA[1]]
    N = _N[0][_N[1]]
    RCOND_, oRCOND = _RCOND
    INFO_ = [0]
    AK = AKM1 = BK = BKM1 = DENOM = EK = T = ANORM = S = YNORM = 0.0
    I = J = JM1 = K = KP = KPS = KS = 0
    A_, oA_ = _A
    s1A = LDA
    oA = oA_ - s1A - 1
    KPVT_, oKPVT_ = _KPVT
    oKPVT = oKPVT_ - 1
    Z_, oZ_ = _Z
    oZ = oZ_ - 1
    for J in range(1, N + 1):
        Z_[oZ+J] = sasum(([J], 0), (A_, oA+J*s1A+1), ([1], 0))
        JM1 = J - 1
        if not JM1 < 1:
            for I in range(1, JM1 + 1):
                Z_[oZ+I] = Z_[oZ+I] + abs(A_[oA+I+J*s1A])
    ANORM = 0.0
    for J in range(1, N + 1):
        ANORM = max(ANORM, Z_[oZ+J])
    ssifa(_A, _LDA, _N, _KPVT, (INFO_, 0))
    EK = 1.0
    for J in range(1, N + 1):
        Z_[oZ+J] = 0.0
    K = N
    while True:
        if K != 0:
            KS = 1
            if KPVT_[oKPVT+K] < 0:
                KS = 2
            KP = abs(KPVT_[oKPVT+K])
            KPS = K + 1 - KS
            if KP != KPS:
                T = Z_[oZ+KPS]
                Z_[oZ+KPS] = Z_[oZ+KP]
                Z_[oZ+KP] = T
            if Z_[oZ+K] != 0.0:
                EK = _sign(EK, Z_[oZ+K])
            Z_[oZ+K] = Z_[oZ+K] + EK
            saxpy(([K - KS], 0), (Z_, oZ+K), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 1:
                if Z_[oZ+K-1] != 0.0:
                    EK = _sign(EK, Z_[oZ+K-1])
                Z_[oZ+K-1] = Z_[oZ+K-1] + EK
                saxpy(([K - KS], 0), (Z_, oZ+K-1), (A_, oA+(K - 1)*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 2:
                if not abs(Z_[oZ+K]) <= abs(A_[oA+K+K*s1A]):
                    S = abs(A_[oA+K+K*s1A])/abs(Z_[oZ+K])
                    sscal(_N, ([S], 0), _Z, ([1], 0))
                    EK = S*EK
                if A_[oA+K+K*s1A] != 0.0:
                    Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
                if A_[oA+K+K*s1A] == 0.0:
                    Z_[oZ+K] = 1.0
            else:
                AK = A_[oA+K+K*s1A]/A_[oA+K+K*s1A-1]
                AKM1 = A_[oA+K+(K - 1)*s1A-1]/A_[oA+K+K*s1A-1]
                BK = Z_[oZ+K]/A_[oA+K+K*s1A-1]
                BKM1 = Z_[oZ+K-1]/A_[oA+K+K*s1A-1]
                DENOM = AK*AKM1 - 1.0
                Z_[oZ+K] = (AKM1*BK - BKM1)/DENOM
                Z_[oZ+K-1] = (AK*BKM1 - BK)/DENOM
            K = K - KS
            continue
        break
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    K = 1
    while True:
        if not K > N:
            KS = 1
            if KPVT_[oKPVT+K] < 0:
                KS = 2
            if K != 1:
                Z_[oZ+K] = Z_[oZ+K] + sdot(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                if KS == 2:
                    Z_[oZ+K+1] = Z_[oZ+K+1] + sdot(([K - 1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                KP = abs(KPVT_[oKPVT+K])
                if KP != K:
                    T = Z_[oZ+K]
                    Z_[oZ+K] = Z_[oZ+KP]
                    Z_[oZ+KP] = T
            K = K + KS
            continue
        break
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = 1.0
    K = N
    while True:
        if K != 0:
            KS = 1
            if KPVT_[oKPVT+K] < 0:
                KS = 2
            if K != KS:
                KP = abs(KPVT_[oKPVT+K])
                KPS = K + 1 - KS
                if KP != KPS:
                    T = Z_[oZ+KPS]
                    Z_[oZ+KPS] = Z_[oZ+KP]
                    Z_[oZ+KP] = T
                saxpy(([K - KS], 0), (Z_, oZ+K), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
                if KS == 2:
                    saxpy(([K - KS], 0), (Z_, oZ+K-1), (A_, oA+(K - 1)*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS != 2:
                if not abs(Z_[oZ+K]) <= abs(A_[oA+K+K*s1A]):
                    S = abs(A_[oA+K+K*s1A])/abs(Z_[oZ+K])
                    sscal(_N, ([S], 0), _Z, ([1], 0))
                    YNORM = S*YNORM
                if A_[oA+K+K*s1A] != 0.0:
                    Z_[oZ+K] = Z_[oZ+K]/A_[oA+K+K*s1A]
                if A_[oA+K+K*s1A] == 0.0:
                    Z_[oZ+K] = 1.0
            else:
                AK = A_[oA+K+K*s1A]/A_[oA+K+K*s1A-1]
                AKM1 = A_[oA+K+(K - 1)*s1A-1]/A_[oA+K+K*s1A-1]
                BK = Z_[oZ+K]/A_[oA+K+K*s1A-1]
                BKM1 = Z_[oZ+K-1]/A_[oA+K+K*s1A-1]
                DENOM = AK*AKM1 - 1.0
                Z_[oZ+K] = (AKM1*BK - BKM1)/DENOM
                Z_[oZ+K-1] = (AK*BKM1 - BK)/DENOM
            K = K - KS
            continue
        break
    S = 1.0/sasum(_N, _Z, ([1], 0))
    sscal(_N, ([S], 0), _Z, ([1], 0))
    YNORM = S*YNORM
    K = 1
    while True:
        if K > N:
            S = 1.0/sasum(_N, _Z, ([1], 0))
            sscal(_N, ([S], 0), _Z, ([1], 0))
            YNORM = S*YNORM
            if ANORM != 0.0:
                RCOND_[oRCOND] = YNORM/ANORM
            if ANORM == 0.0:
                RCOND_[oRCOND] = 0.0
            return
        KS = 1
        if KPVT_[oKPVT+K] < 0:
            KS = 2
        if K != 1:
            Z_[oZ+K] = Z_[oZ+K] + sdot(([K - 1], 0), (A_, oA+K*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            if KS == 2:
                Z_[oZ+K+1] = Z_[oZ+K+1] + sdot(([K - 1], 0), (A_, oA+(K + 1)*s1A+1), ([1], 0), (Z_, oZ+1), ([1], 0))
            KP = abs(KPVT_[oKPVT+K])
            if KP != K:
                T = Z_[oZ+K]
                Z_[oZ+K] = Z_[oZ+KP]
                Z_[oZ+KP] = T
        K = K + KS
        continue
