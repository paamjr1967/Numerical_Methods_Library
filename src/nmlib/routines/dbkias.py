from .._rt import sqrt
from .d1mach import d1mach
from .dbdiff import dbdiff
from .dgamrn import dgamrn
from .dhkseq import dhkseq

HRTPI = 0.886226925452758
B = [1.0, 1.0, -2.0, 1.0, -8.0, 6.0, 1.0, -22.0, 58.0, -24.0, 1.0, -52.0, 328.0, -444.0, 120.0, 1.0, -114.0, 
    1452.0, -4400.0, 3708.0, -720.0, 1.0, -240.0, 5610.0, -32120.0, 58140.0, -33984.0, 5040.0, 1.0, -494.0, 
    19950.0, -195800.0, 644020.0, -785304.0, 341136.0, -40320.0, 1.0, -1004.0, 67260.0, -1062500.0, 
    5765500.0, -12440064.0, 11026296.0, -3733920.0, 362880.0, 1.0, -2026.0, 218848.0, -5326160.0, 
    44765000.0, -155357384.0, 238904904.0, -162186912.0, 44339040.0, -3628800.0, 1.0, -4072.0, 695038.0, 
    -25243904.0, 314369720.0, -1648384304.0, 4002695088.0, -4642163952.0, 2507481216.0, -568356480.0, 
    39916800.0, 1.0, -8166.0, 2170626.0, -114876376.0, 2051482776.0, -15548960784.0, 56041398784.0, 
    -101180433024.0, 92199790224.0, -40788301824.0, 7827719040.0, -479001600.0, 1.0, -16356.0, 6699696.0, 
    -507259276.0, 12669817776.0, -134323420224.0, 687720046384.0, -1818188642304.0, 2549865473424.0, 
    -1883079661824.0, 697929436800.0, -115336085760.0, 6227020800.0, 1.0, -32738.0, 20507988.0, 
    -2189829808.0, 75016052228.0, -1084676512416.0, 7634832149392.0, -28299910066112.0, 57494373464592.0, 
    -64728375139872.0, 39689578055808.0, -12550904017920.0, 1810992556800.0, -87178291200.0, 1.0, -65504.0, 
    62407890.0, -9292526920.0, 429826006340.0, -8308444327968.0, 78391384831312.0, -394365587815520.0, 
    1111747472569680.0, -1797171220690560.0, 1666424486271456.0, -865023253219584.0, 236908271543040.0, 
    -30196376985600.0, 1307674368000.0]
BND = [1.0, 1.0, 1.0, 1.0, 3.1, 5.18, 11.7, 29.8, 90.4, 297.0, 1070.0, 4290.0, 18100.0, 84700.0, 408000.0]

def dbkias(_X, _N, _KTRMS, _T, _ANS, _IND, _MS, _GMRN, _H, _IERR):
    """Subsidiary to DBSKIN"""
    X = _X[0][_X[1]]
    N = _N[0][_N[1]]
    KTRMS = _KTRMS[0][_KTRMS[1]]
    ANS_, oANS = _ANS
    IND = _IND[0][_IND[1]]
    MS_, oMS = _MS
    GMRN_, oGMRN = _GMRN
    IERR_, oIERR = _IERR
    I = II = J = JMI = JN = K = KK = KM = MM = MP = 0
    DEN1 = DEN2 = DEN3 = ER = ERR = FJ = FK = FLN = FM1 = G1 = GS = HN = 0.0
    RAT = RG1 = RXP = RZ = RZX = SS = SUMI = SUMJ = TOL = Z = 0.0
    T_, oT_ = _T
    oT = oT_ - 1
    H_, oH_ = _H
    oH = oH_ - 1
    S = [0.0]*31
    V = [0.0]*52
    W = [0.0]*52
    XP = [0.0]*16
    _j = 0
    IERR_[oIERR] = 0
    TOL = max(d1mach(([4], 0)), 1e-18)
    FLN = float(N)
    RZ = 1.0/(X + FLN)
    RZX = X*RZ
    Z = 0.5*(X + FLN)
    if not IND > 1:
        GMRN_[oGMRN] = dgamrn(([Z], 0))
    GS = HRTPI*GMRN_[oGMRN]
    G1 = GS + GS
    RG1 = 1.0/G1
    GMRN_[oGMRN] = (RZ + RZ)/GMRN_[oGMRN]
    if not IND > 1:
        _p1 = 0
        while True:
            if _p1 == 0:
                HN = 0.5*FLN
                DEN2 = float(KTRMS + KTRMS + N)
                DEN3 = DEN2 - 2.0
                DEN1 = X + DEN2
                ERR = RG1*(X + X)/(DEN1 - 1.0)
                if N != 0:
                    RAT = 1.0/(FLN*FLN)
                if KTRMS != 0:
                    FJ = float(KTRMS)
                    RAT = 0.25/(HRTPI*DEN3*sqrt(FJ))
                ERR = ERR*RAT
                FJ = -3.0
                _r2 = range(1, 16)
                for J in _r2:
                    if J <= 5:
                        ERR = ERR/DEN1
                    FM1 = max(1.0, FJ)
                    FJ = FJ + 1.0
                    ER = BND[J-1]*ERR
                    if KTRMS != 0:
                        ER = ER/FM1
                        if ER < TOL:
                            _p1 = 60
                            _j = 60
                            break
                        if J >= 5:
                            ERR = ERR/DEN3
                    else:
                        ER = ER*(1.0 + HN/FM1)
                        if ER < TOL:
                            _p1 = 60
                            _j = 60
                            break
                        if J >= 5:
                            ERR = ERR/FLN
                else: J = _r2.start + len(_r2)*_r2.step
                if _j:
                    _j = 0; continue
                IERR_[oIERR] = 2
                return
            if _p1 == 60:
                MS_[oMS] = J
            break
    MM = MS_[oMS] + MS_[oMS]
    MP = MM + 1
    if not IND > 1:
        dhkseq(([Z], 0), ([MM], 0), _H, _IERR)
    else:
        RAT = Z/(Z - 0.5)
        RXP = RAT
        _r3 = range(1, MM + 1)
        for I in _r3:
            H_[oH+I] = RXP*(1.0 - H_[oH+I])
            RXP = RXP*RAT
        else: I = _r3.start + len(_r3)*_r3.step
    S[0] = 1.0
    FK = 1.0
    for K in range(2, MP + 1):
        SS = 0.0
        KM = K - 1
        I = KM
        _r4 = range(1, KM + 1)
        for J in _r4:
            SS = SS + S[J-1]*H_[oH+I]
            I = I - 1
        else: J = _r4.start + len(_r4)*_r4.step
        S[K-1] = SS/FK
        FK = FK + 1.0
    if KTRMS != 0:
        FK = 0.0
        SS = 0.0
        RG1 = RG1/Z
        for K in range(1, KTRMS + 1):
            V[K-1] = Z/(Z + FK)
            W[K-1] = T_[oT+K]*V[K-1]
            SS = SS + W[K-1]
            FK = FK + 1.0
        S[0] = S[0] - SS*RG1
        _r5 = range(2, MP + 1)
        for I in _r5:
            SS = 0.0
            for K in range(1, KTRMS + 1):
                W[K-1] = W[K-1]*V[K-1]
                SS = SS + W[K-1]
            S[I-1] = S[I-1] - SS*RG1
        else: I = _r5.start + len(_r5)*_r5.step
    SUMJ = 0.0
    JN = 1
    RXP = 1.0
    XP[0] = 1.0
    _r6 = range(1, MS_[oMS] + 1)
    for J in _r6:
        JN = JN + J - 1
        XP[J] = XP[J-1]*RZX
        RXP = RXP*RZ
        SUMI = 0.0
        II = JN
        _r7 = range(1, J + 1)
        for I in _r7:
            JMI = J - I + 1
            KK = J + I + 1
            for K in range(1, JMI + 1):
                V[K-1] = S[KK-1]*XP[K-1]
                KK = KK + 1
            dbdiff(([JMI], 0), (V, 0))
            SUMI = SUMI + B[II-1]*V[JMI-1]*XP[I]
            II = II + 1
        else: I = _r7.start + len(_r7)*_r7.step
        SUMJ = SUMJ + SUMI*RXP
    else: J = _r6.start + len(_r6)*_r6.step
    ANS_[oANS] = GS*(S[0] - SUMJ)
    return
