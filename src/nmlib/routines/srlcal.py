from .scopy import scopy
from .sscal import sscal

def srlcal(_N, _KMP, _LL, _MAXL, _V, _Q, _RL, _SNORMW, _PROD, _R0NRM):
    """Internal routine for SGMRES."""
    N = _N[0][_N[1]]
    KMP = _KMP[0][_KMP[1]]
    LL = _LL[0][_LL[1]]
    MAXL = _MAXL[0][_MAXL[1]]
    SNORMW = _SNORMW[0][_SNORMW[1]]
    PROD = _PROD[0][_PROD[1]]
    R0NRM = _R0NRM[0][_R0NRM[1]]
    C = S = TEM = 0.0
    I = I2 = IP1 = K = LLM1 = LLP1 = 0
    V_, oV_ = _V
    s1V = N
    oV = oV_ - s1V - 1
    Q_, oQ_ = _Q
    oQ = oQ_ - 1
    RL_, oRL_ = _RL
    oRL = oRL_ - 1
    if KMP == MAXL:
        scopy(_N, (V_, oV+s1V+1), ([1], 0), _RL, ([1], 0))
        LLM1 = LL - 1
        for I in range(1, LLM1 + 1):
            IP1 = I + 1
            I2 = I*2
            S = Q_[oQ+I2]
            C = Q_[oQ+I2-1]
            for K in range(1, N + 1):
                RL_[oRL+K] = S*RL_[oRL+K] + C*V_[oV+K+IP1*s1V]
        S = Q_[oQ+2*LL]
        C = Q_[oQ+2*LL-1]/SNORMW
        LLP1 = LL + 1
        for K in range(1, N + 1):
            RL_[oRL+K] = S*RL_[oRL+K] + C*V_[oV+K+LLP1*s1V]
    TEM = R0NRM*PROD
    sscal(_N, ([TEM], 0), _RL, ([1], 0))
    return
