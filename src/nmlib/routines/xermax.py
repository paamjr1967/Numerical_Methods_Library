from .j4save import j4save

def xermax(_MAX):
    """Set maximum number of times any error message is to be printed."""
    MAX = _MAX[0][_MAX[1]]
    JUNK = j4save(([4], 0), _MAX, ([True], 0))
    return
