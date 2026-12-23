from .._rt import log
from .d1mach import d1mach
from .dpsixn import dpsixn

C = [1.5707963267948966, 1.0]

def dbkisr(_X, _N, _SUM, _IERR):
    """Subsidiary to DBSKIN"""
    X = _X[0][_X[1]]
    N = _N[0][_N[1]]
    SUM_, oSUM = _SUM
    IERR_, oIERR = _IERR
    I = K = KK = KKN = K1 = NP = 0
    AK = ATOL = BK = FK = FN = HX = HXS = POL = PR = TKP = TOL = TRM = 0.0
    XLN = 0.0
    IERR_[oIERR] = 0
    TOL = max(d1mach(([4], 0)), 1e-18)
    if X < TOL:
        if N > 0:
            SUM_[oSUM] = C[N-1]
            return
        HX = X*0.5
        SUM_[oSUM] = dpsixn(([1], 0)) - log(HX)
        return
    PR = 1.0
    POL = 0.0
    if N != 0:
        for I in range(1, N + 1):
            POL = -(POL*X) + C[I-1]
            PR = PR*X/I
    HX = X*0.5
    HXS = HX*HX
    XLN = log(HX)
    NP = N + 1
    TKP = 3.0
    FK = 2.0
    FN = float(N)
    BK = 4.0
    AK = 2.0/((FN + 1.0)*(FN + 2.0))
    SUM_[oSUM] = AK*(dpsixn(([N + 3], 0)) - dpsixn(([3], 0)) + dpsixn(([2], 0)) - XLN)
    ATOL = SUM_[oSUM]*TOL*0.75
    for K in range(2, 21):
        AK = AK*(HXS/BK)*((TKP + 1.0)/(TKP + FN + 1.0))*(TKP/(TKP + FN))
        K1 = K + 1
        KK = K1 + K
        KKN = KK + N
        TRM = (dpsixn(([K1], 0)) + dpsixn(([KKN], 0)) - dpsixn(([KK], 0)) - XLN)*AK
        SUM_[oSUM] = SUM_[oSUM] + TRM
        if abs(TRM) <= ATOL:
            SUM_[oSUM] = (SUM_[oSUM]*HXS + dpsixn(([NP], 0)) - XLN)*PR
            if N == 1:
                SUM_[oSUM] = -SUM_[oSUM]
            SUM_[oSUM] = POL + SUM_[oSUM]
            return
        TKP = TKP + 2.0
        BK = BK + TKP
        FK = FK + 1.0
    IERR_[oIERR] = 2
    return
