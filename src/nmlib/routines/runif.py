from .rand import rand

NOLD_ = [-1]
FLOATN_ = [0.0]

def runif(_T, _N):
    """Generate a uniformly distributed random number."""
    RUNIF = 0.0
    N = _N[0][_N[1]]
    I = J = 0
    T_, oT_ = _T
    oT = oT_ - 1
    _p1 = 0
    while True:
        if _p1 == 0:
            if N != NOLD_[0]:
                NOLD_[0] = abs(N)
                FLOATN_[0] = float(NOLD_[0])
                if N < 0:
                    DUMMY = rand((T_, oT+NOLD_[0]+1))
                if N < 0:
                    _p1 = 20
                    continue
                for I in range(1, NOLD_[0] + 1):
                    T_[oT+I] = rand(([0.0], 0))
                T_[oT+NOLD_[0]+1] = rand(([0.0], 0))
            _p1 = 20
        if _p1 == 20:
            J = int(T_[oT+NOLD_[0]+1]*FLOATN_[0] + 1.0)
            T_[oT+NOLD_[0]+1] = T_[oT+J]
            RUNIF = T_[oT+J]
            T_[oT+J] = rand(([0.0], 0))
            return RUNIF
        break
    return RUNIF
