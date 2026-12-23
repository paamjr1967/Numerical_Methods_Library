def pythag(_A, _B):
    """Compute the complex square root of a complex number without destructive overflow or underflow."""
    PYTHAG = 0.0
    A = _A[0][_A[1]]
    B = _B[0][_B[1]]
    P = Q = R = S = T = 0.0
    P = max(abs(A), abs(B))
    Q = min(abs(A), abs(B))
    if Q == 0.0:
        PYTHAG = P
        return PYTHAG
    while True:
        R = (Q/P)**2
        T = 4.0 + R
        if T == 4.0:
            PYTHAG = P
            return PYTHAG
        S = R/T
        P = P + 2.0*P*S
        Q = Q*S
        continue
    return PYTHAG
