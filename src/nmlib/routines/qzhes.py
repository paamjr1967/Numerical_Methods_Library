from .._rt import _sign, sqrt

def qzhes(_NM, _N, _A, _B, _MATZ, _Z):
    """The first step of the QZ algorithm for solving generalized matrix eigenproblems.  Accepts a pair of real general matrices and reduces one of them to upper Hessenberg and the other to upper triangular form using orthogonal transformations. Usually followed by QZIT, QZVAL, QZVEC."""
    NM = _NM[0][_NM[1]]
    N = _N[0][_N[1]]
    MATZ = _MATZ[0][_MATZ[1]]
    I = J = K = L = LB = L1 = NK1 = NM1 = NM2 = 0
    R = S = T = U1 = U2 = V1 = V2 = RHO = 0.0
    A_, oA_ = _A
    s1A = NM
    oA = oA_ - s1A - 1
    B_, oB_ = _B
    s1B = NM
    oB = oB_ - s1B - 1
    Z_, oZ_ = _Z
    s1Z = NM
    oZ = oZ_ - s1Z - 1
    if MATZ:
        for I in range(1, N + 1):
            for J in range(1, N + 1):
                Z_[oZ+I+J*s1Z] = 0.0
            Z_[oZ+I+I*s1Z] = 1.0
    if N <= 1:
        return
    NM1 = N - 1
    _r1 = range(1, NM1 + 1)
    for L in _r1:
        L1 = L + 1
        S = 0.0
        for I in range(L1, N + 1):
            S = S + abs(B_[oB+I+L*s1B])
        if S != 0.0:
            S = S + abs(B_[oB+L+L*s1B])
            R = 0.0
            for I in range(L, N + 1):
                B_[oB+I+L*s1B] = B_[oB+I+L*s1B]/S
                R = R + B_[oB+I+L*s1B]**2
            R = _sign(sqrt(R), B_[oB+L+L*s1B])
            B_[oB+L+L*s1B] = B_[oB+L+L*s1B] + R
            RHO = R*B_[oB+L+L*s1B]
            for J in range(L1, N + 1):
                T = 0.0
                for I in range(L, N + 1):
                    T = T + B_[oB+I+L*s1B]*B_[oB+I+J*s1B]
                T = -(T/RHO)
                for I in range(L, N + 1):
                    B_[oB+I+J*s1B] = B_[oB+I+J*s1B] + T*B_[oB+I+L*s1B]
            for J in range(1, N + 1):
                T = 0.0
                for I in range(L, N + 1):
                    T = T + B_[oB+I+L*s1B]*A_[oA+I+J*s1A]
                T = -(T/RHO)
                for I in range(L, N + 1):
                    A_[oA+I+J*s1A] = A_[oA+I+J*s1A] + T*B_[oB+I+L*s1B]
            B_[oB+L+L*s1B] = -(S*R)
            for I in range(L1, N + 1):
                B_[oB+I+L*s1B] = 0.0
    else: L = _r1.start + len(_r1)*_r1.step
    if N == 2:
        return
    NM2 = N - 2
    for K in range(1, NM2 + 1):
        NK1 = NM1 - K
        for LB in range(1, NK1 + 1):
            L = N - LB
            L1 = L + 1
            S = abs(A_[oA+L+K*s1A]) + abs(A_[oA+L1+K*s1A])
            if S != 0.0:
                U1 = A_[oA+L+K*s1A]/S
                U2 = A_[oA+L1+K*s1A]/S
                R = _sign(sqrt(U1*U1 + U2*U2), U1)
                V1 = -((U1 + R)/R)
                V2 = -(U2/R)
                U2 = V2/V1
                for J in range(K, N + 1):
                    T = A_[oA+L+J*s1A] + U2*A_[oA+L1+J*s1A]
                    A_[oA+L+J*s1A] = A_[oA+L+J*s1A] + T*V1
                    A_[oA+L1+J*s1A] = A_[oA+L1+J*s1A] + T*V2
                A_[oA+L1+K*s1A] = 0.0
                for J in range(L, N + 1):
                    T = B_[oB+L+J*s1B] + U2*B_[oB+L1+J*s1B]
                    B_[oB+L+J*s1B] = B_[oB+L+J*s1B] + T*V1
                    B_[oB+L1+J*s1B] = B_[oB+L1+J*s1B] + T*V2
                S = abs(B_[oB+L1+L1*s1B]) + abs(B_[oB+L1+L*s1B])
                if S == 0.0:
                    continue
                U1 = B_[oB+L1+L1*s1B]/S
                U2 = B_[oB+L1+L*s1B]/S
                R = _sign(sqrt(U1*U1 + U2*U2), U1)
                V1 = -((U1 + R)/R)
                V2 = -(U2/R)
                U2 = V2/V1
                for I in range(1, L1 + 1):
                    T = B_[oB+I+L1*s1B] + U2*B_[oB+I+L*s1B]
                    B_[oB+I+L1*s1B] = B_[oB+I+L1*s1B] + T*V1
                    B_[oB+I+L*s1B] = B_[oB+I+L*s1B] + T*V2
                B_[oB+L1+L*s1B] = 0.0
                for I in range(1, N + 1):
                    T = A_[oA+I+L1*s1A] + U2*A_[oA+I+L*s1A]
                    A_[oA+I+L1*s1A] = A_[oA+I+L1*s1A] + T*V1
                    A_[oA+I+L*s1A] = A_[oA+I+L*s1A] + T*V2
                if not MATZ:
                    continue
                for I in range(1, N + 1):
                    T = Z_[oZ+I+L1*s1Z] + U2*Z_[oZ+I+L*s1Z]
                    Z_[oZ+I+L1*s1Z] = Z_[oZ+I+L1*s1Z] + T*V1
                    Z_[oZ+I+L*s1Z] = Z_[oZ+I+L*s1Z] + T*V2
    return
