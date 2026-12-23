from .._rt import _sign, sqrt
from .ddot import ddot

def dohtrl(_Q, _N, _NRDA, _DIAG, _IRANK, _DIV, _TD):
    """Subsidiary to DBVSUP and DSUDS"""
    N = _N[0][_N[1]]
    NRDA = _NRDA[0][_NRDA[1]]
    IRANK = _IRANK[0][_IRANK[1]]
    IRP = J = K = KIR = KIRM = L = NMIR = 0
    DD = DIAGK = QS = SIG = SQD = TDV = 0.0
    Q_, oQ_ = _Q
    s1Q = NRDA
    oQ = oQ_ - s1Q - 1
    DIAG_, oDIAG_ = _DIAG
    oDIAG = oDIAG_ - 1
    DIV_, oDIV_ = _DIV
    oDIV = oDIV_ - 1
    TD_, oTD_ = _TD
    oTD = oTD_ - 1
    NMIR = N - IRANK
    IRP = IRANK + 1
    for K in range(1, IRANK + 1):
        KIR = IRP - K
        DIAGK = DIAG_[oDIAG+KIR]
        SIG = DIAGK*DIAGK + ddot(([NMIR], 0), (Q_, oQ+IRP+KIR*s1Q), ([1], 0), (Q_, oQ+IRP+KIR*s1Q), ([1], 0))
        DD = _sign(sqrt(SIG), -DIAGK)
        DIV_[oDIV+KIR] = DD
        TDV = DIAGK - DD
        TD_[oTD+KIR] = TDV
        if K != IRANK:
            KIRM = KIR - 1
            SQD = DD*DIAGK - SIG
            for J in range(1, KIRM + 1):
                QS = (TDV*Q_[oQ+KIR+J*s1Q] + ddot(([NMIR], 0), (Q_, oQ+IRP+J*s1Q), ([1], 0), (Q_, oQ+IRP+KIR*s1Q), ([1], 0)))/SQD
                Q_[oQ+KIR+J*s1Q] = Q_[oQ+KIR+J*s1Q] + QS*TDV
                for L in range(IRP, N + 1):
                    Q_[oQ+L+J*s1Q] = Q_[oQ+L+J*s1Q] + QS*Q_[oQ+L+KIR*s1Q]
    return
