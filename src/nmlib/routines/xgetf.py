from .j4save import j4save

def xgetf(_KONTRL):
    """Return the current value of the error control flag."""
    KONTRL_, oKONTRL = _KONTRL
    KONTRL_[oKONTRL] = j4save(([2], 0), ([0], 0), ([False], 0))
    return
