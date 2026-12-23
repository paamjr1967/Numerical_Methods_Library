from .._rt import _pad

def aaaaaa(_VER):
    """SLATEC Common Mathematical Library disclaimer and version."""
    VER_, oVER = _VER
    VER_[oVER] = _pad(' 4.1', len(VER_[oVER]))
    return
