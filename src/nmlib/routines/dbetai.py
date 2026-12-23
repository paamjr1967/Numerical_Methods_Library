from .._rt import _aint, exp, log
from .d1mach import d1mach
from .dlbeta import dlbeta
from .xermsg import xermsg

ALNEPS_ = [0.0]
ALNSML_ = [0.0]
EPS_ = [0.0]
SML_ = [0.0]
FIRST_ = [True]

def dbetai(_X, _PIN, _QIN):
    """Calculate the incomplete Beta function."""
    DBETAI = 0.0
    X = _X[0][_X[1]]
    PIN = _PIN[0][_PIN[1]]
    QIN = _QIN[0][_QIN[1]]
    C = FINSUM = P = PS = Q = TERM = XB = XI = Y = P1 = 0.0
    N = I = IB = 0
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            if FIRST_[0]:
                EPS_[0] = d1mach(([3], 0))
                ALNEPS_[0] = log(EPS_[0])
                SML_[0] = d1mach(([1], 0))
                ALNSML_[0] = log(SML_[0])
            FIRST_[0] = False
            if X < 0.0 or X > 1.0:
                xermsg((['SLATEC'], 0), (['DBETAI'], 0), (['X IS NOT IN THE RANGE (0,1)'], 0), ([1], 0), ([2], 0))
            if PIN <= 0.0 or QIN <= 0.0:
                xermsg((['SLATEC'], 0), (['DBETAI'], 0), (['P AND/OR Q IS LE ZERO'], 0), ([2], 0), ([2], 0))
            Y = X
            P = PIN
            Q = QIN
            if not (Q <= P and X < 0.8):
                if X < 0.2:
                    _p1 = 20
                    continue
                Y = 1.0 - Y
                P = QIN
                Q = PIN
            _p1 = 20
        if _p1 == 20:
            if (P + Q)*Y/(P + 1.0) < EPS_[0]:
                DBETAI = 0.0
                XB = P*log(max(Y, SML_[0])) - log(P) - dlbeta(([P], 0), ([Q], 0))
                if XB > ALNSML_[0] and Y != 0.0:
                    DBETAI = exp(XB)
                if Y != X or P != PIN:
                    DBETAI = 1.0 - DBETAI
                return DBETAI
            PS = Q - _aint(Q)
            if PS == 0.0:
                PS = 1.0
            XB = P*log(Y) - dlbeta(([PS], 0), ([P], 0)) - log(P)
            DBETAI = 0.0
            if not XB < ALNSML_[0]:
                DBETAI = exp(XB)
                TERM = DBETAI*P
                if PS == 1.0:
                    _p1 = 40
                    continue
                N = int(max(ALNEPS_[0]/log(Y), 4.0))
                for I in range(1, N + 1):
                    XI = float(I)
                    TERM = TERM*(XI - PS)*Y/XI
                    DBETAI = DBETAI + TERM/(P + XI)
            _p1 = 40
        if _p1 == 40:
            if not Q <= 1.0:
                _p2 = 0
                while True:
                    if _p2 == 0:
                        XB = P*log(Y) + Q*log(1.0 - Y) - dlbeta(([P], 0), ([Q], 0)) - log(Q)
                        IB = int(max(XB/ALNSML_[0], 0.0))
                        TERM = exp(XB - IB*ALNSML_[0])
                        C = 1.0/(1.0 - Y)
                        P1 = Q*C/(P + Q - 1.0)
                        FINSUM = 0.0
                        N = int(Q)
                        if Q == float(N):
                            N = N - 1
                        for I in range(1, N + 1):
                            if P1 <= 1.0 and TERM/EPS_[0] <= FINSUM:
                                _p2 = 60
                                _j = 60
                                break
                            XI = float(I)
                            TERM = (Q - XI + 1.0)*C*TERM/(P + Q - XI)
                            if TERM > 1.0:
                                IB = IB - 1
                            if TERM > 1.0:
                                TERM = TERM*SML_[0]
                            if IB == 0:
                                FINSUM = FINSUM + TERM
                        if _j:
                            _j = 0; continue
                        _p2 = 60
                    if _p2 == 60:
                        DBETAI = DBETAI + FINSUM
                    break
            if Y != X or P != PIN:
                DBETAI = 1.0 - DBETAI
            DBETAI = max(min(DBETAI, 1.0), 0.0)
            return DBETAI
        break
    return DBETAI
