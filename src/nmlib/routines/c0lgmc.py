from .._rt import clog
from .c9ln2r import c9ln2r
from .r1mach import r1mach

RBIG_ = [0.0]

def c0lgmc(_Z):
    """Evaluate (Z+0.5)*LOG((Z+1.)/Z) - 1.0 with relative accuracy."""
    C0LGMC = complex(0.0, 0.0)
    Z = _Z[0][_Z[1]]
    Q = complex(0.0, 0.0)
    CABSZ = 0.0
    if RBIG_[0] == 0.0:
        RBIG_[0] = 1.0/r1mach(([3], 0))
    CABSZ = abs(Z)
    if CABSZ > RBIG_[0]:
        C0LGMC = -((Z + 0.5)*clog(Z)) - Z
    if CABSZ > RBIG_[0]:
        return C0LGMC
    Q = 1.0/Z
    if CABSZ <= 1.23:
        C0LGMC = (Z + 0.5)*clog(1.0 + Q) - 1.0
    if CABSZ > 1.23:
        C0LGMC = ((1.0 + 0.5*Q)*c9ln2r(([Q], 0)) - 0.25)*(Q*Q)
    return C0LGMC
