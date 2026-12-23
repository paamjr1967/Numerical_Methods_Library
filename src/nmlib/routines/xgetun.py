from .j4save import j4save

def xgetun(_IUNIT):
    """Return the (first) output file to which error messages are being sent."""
    IUNIT_, oIUNIT = _IUNIT
    IUNIT_[oIUNIT] = j4save(([3], 0), ([0], 0), ([False], 0))
    return
