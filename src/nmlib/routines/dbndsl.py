from .._rt import sqrt
from .xermsg import xermsg

def dbndsl(_MODE, _G, _MDG, _NB, _IP, _IR, _X, _N, _RNORM):
    """Solve the least squares problem for a banded matrix using sequential accumulation of rows of the data matrix. Exactly one right-hand side vector is permitted."""
    MODE = _MODE[0][_MODE[1]]
    MDG = _MDG[0][_MDG[1]]
    NB = _NB[0][_NB[1]]
    IP = _IP[0][_IP[1]]
    IR = _IR[0][_IR[1]]
    N = _N[0][_N[1]]
    RNORM_, oRNORM = _RNORM
    ZERO = RSQ = S = 0.0
    J = NP1 = IRM1 = II = I = L = IE = JG = IX = I1 = I2 = NERR = 0
    IOPT = 0
    G_, oG_ = _G
    s1G = MDG
    oG = oG_ - s1G - 1
    X_, oX_ = _X
    oX = oX_ - 1
    _j = 0
    _p1 = 0
    while True:
        if _p1 == 0:
            ZERO = 0.0
            RNORM_[oRNORM] = ZERO
            _t2 = MODE
            if _t2 == 1:
                _p1 = 10
                continue
            if _t2 == 2:
                _p1 = 90
                continue
            if _t2 == 3:
                _p1 = 50
                continue
            _p1 = 10
        if _p1 == 10:
            for J in range(1, N + 1):
                X_[oX+J] = G_[oG+J+(NB + 1)*s1G]
            RSQ = ZERO
            NP1 = N + 1
            IRM1 = IR - 1
            if not NP1 > IRM1:
                for J in range(NP1, IRM1 + 1):
                    RSQ = RSQ + G_[oG+J+(NB + 1)*s1G]**2
                RNORM_[oRNORM] = sqrt(RSQ)
            _p1 = 50
        if _p1 == 50:
            for II in range(1, N + 1):
                _p3 = 0
                while True:
                    if _p3 == 0:
                        I = N + 1 - II
                        S = ZERO
                        L = max(0, I - IP)
                        if I != N:
                            IE = min(N + 1 - I, NB)
                            for J in range(2, IE + 1):
                                JG = J + L
                                IX = I - 1 + J
                                S = S + G_[oG+I+JG*s1G]*X_[oX+IX]
                        _t4 = G_[oG+I+(L + 1)*s1G]
                        if _t4 < 0:
                            _p3 = 80
                            continue
                        if _t4 == 0:
                            _p1 = 130
                            _j = 130
                            break
                        _p3 = 80
                        continue
                    if _p3 == 80:
                        X_[oX+I] = (X_[oX+I] - S)/G_[oG+I+(L + 1)*s1G]
                    break
                if _j: break
            if _j:
                _j = 0; continue
            return
        if _p1 == 90:
            for J in range(1, N + 1):
                _p5 = 0
                while True:
                    if _p5 == 0:
                        S = ZERO
                        if J != 1:
                            I1 = max(1, J - NB + 1)
                            I2 = J - 1
                            _r6 = range(I1, I2 + 1)
                            for I in _r6:
                                L = J - I + 1 + max(0, I - IP)
                                S = S + X_[oX+I]*G_[oG+I+L*s1G]
                            else: I = _r6.start + len(_r6)*_r6.step
                        L = max(0, J - IP)
                        _t7 = G_[oG+J+(L + 1)*s1G]
                        if _t7 < 0:
                            _p5 = 120
                            continue
                        if _t7 == 0:
                            _p1 = 130
                            _j = 130
                            break
                        _p5 = 120
                        continue
                    if _p5 == 120:
                        X_[oX+J] = (X_[oX+J] - S)/G_[oG+J+(L + 1)*s1G]
                    break
                if _j: break
            if _j:
                _j = 0; continue
            return
        if _p1 == 130:
            NERR = 1
            IOPT = 2
            xermsg((['SLATEC'], 0), (['DBNDSL'], 0), (['A ZERO DIAGONAL TERM IS IN THE N BY N UPPER TRIANGULAR ' + 'MATRIX.'], 0), ([NERR], 0), ([IOPT], 0))
            return
        break
