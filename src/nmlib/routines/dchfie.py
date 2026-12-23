FOUR = 4.0
HALF = 0.5
SIX = 6.0
THREE = 3.0
TWO = 2.0

def dchfie(_X1, _X2, _F1, _F2, _D1, _D2, _A, _B):
    """Evaluates integral of a single cubic for DPCHIA"""
    DCHFIE = 0.0
    X1 = _X1[0][_X1[1]]
    X2 = _X2[0][_X2[1]]
    F1 = _F1[0][_F1[1]]
    F2 = _F2[0][_F2[1]]
    D1 = _D1[0][_D1[1]]
    D2 = _D2[0][_D2[1]]
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    DTERM = FTERM = H = PHIA1 = PHIA2 = PHIB1 = PHIB2 = PSIA1 = PSIA2 = PSIB1 = PSIB2 = TA1 = 0.0
    TA2 = TB1 = TB2 = UA1 = UA2 = UB1 = UB2 = 0.0
    if X1 == X2:
        DCHFIE = 0.0
    else:
        H = X2 - X1
        TA1 = (A - X1)/H
        TA2 = (X2 - A)/H
        TB1 = (B - X1)/H
        TB2 = (X2 - B)/H
        UA1 = TA1**3
        PHIA1 = UA1*(TWO - TA1)
        PSIA1 = UA1*(THREE*TA1 - FOUR)
        UA2 = TA2**3
        PHIA2 = UA2*(TWO - TA2)
        PSIA2 = -(UA2*(THREE*TA2 - FOUR))
        UB1 = TB1**3
        PHIB1 = UB1*(TWO - TB1)
        PSIB1 = UB1*(THREE*TB1 - FOUR)
        UB2 = TB2**3
        PHIB2 = UB2*(TWO - TB2)
        PSIB2 = -(UB2*(THREE*TB2 - FOUR))
        FTERM = F1*(PHIA2 - PHIB2) + F2*(PHIB1 - PHIA1)
        DTERM = (D1*(PSIA2 - PSIB2) + D2*(PSIB1 - PSIA1))*(H/SIX)
        DCHFIE = HALF*H*(FTERM + DTERM)
    return DCHFIE
