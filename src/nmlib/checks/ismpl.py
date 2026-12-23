from ..routines.rand import rand

def ismpl(_N, _M, _INDX):
    """Generate integer sample. This routine picks M 'random' integers in the range 1 to N without any repetitions."""
    N = _N[0][_N[1]]
    M = _M[0][_M[1]]
    DUMMY = 0.0
    I = ID = J = 0
    INDX_, oINDX_ = _INDX
    oINDX = oINDX_ - 1
    _j = 0
    DUMMY = 0.0
    if N*M < 0 or M > N:
        return
    INDX_[oINDX+1] = int(rand(([DUMMY], 0))*N) + 1
    for I in range(2, M + 1):
        while True:
            ID = int(rand(([DUMMY], 0))*N) + 1
            for J in range(1, I):
                if ID == INDX_[oINDX+J]:
                    _j = 10
                    break
            if _j:
                _j = 0; continue
            break
        INDX_[oINDX+I] = ID
    return
