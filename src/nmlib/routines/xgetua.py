from .j4save import j4save

def xgetua(_IUNITA, _N):
    """Return unit number(s) to which error messages are being sent."""
    N_, oN = _N
    I = INDEX = 0
    IUNITA_, oIUNITA_ = _IUNITA
    oIUNITA = oIUNITA_ - 1
    N_[oN] = j4save(([5], 0), ([0], 0), ([False], 0))
    for I in range(1, N_[oN] + 1):
        INDEX = I + 4
        if I == 1:
            INDEX = 3
        IUNITA_[oIUNITA+I] = j4save(([INDEX], 0), ([0], 0), ([False], 0))
    return
