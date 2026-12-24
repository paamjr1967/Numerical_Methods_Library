"""Structures of the GNU Scientific Library 2.9 (GNU General Public License, version 3 or later)."""
from ._rt import _Struct, _sarr

class gsl_function_struct(_Struct):
    __slots__ = ('function', 'params')
    def __init__(self, function=None, params=None):
        self.function = function
        self.params = params
    def copy(self):
        return gsl_function_struct(self.function, self.params)

class gsl_function_fdf_struct(_Struct):
    __slots__ = ('f', 'df', 'fdf', 'params')
    def __init__(self, f=None, df=None, fdf=None, params=None):
        self.f = f
        self.df = df
        self.fdf = fdf
        self.params = params
    def copy(self):
        return gsl_function_fdf_struct(self.f, self.df, self.fdf, self.params)

class gsl_function_vec_struct(_Struct):
    __slots__ = ('function', 'params')
    def __init__(self, function=None, params=None):
        self.function = function
        self.params = params
    def copy(self):
        return gsl_function_vec_struct(self.function, self.params)

class gsl_block_long_double_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_long_double_struct(self.size, self.data)

class gsl_vector_long_double(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_long_double(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_long_double_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_long_double() if vector is None else vector
    def copy(self):
        return _gsl_vector_long_double_view(self.vector.copy())

class _gsl_vector_long_double_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_long_double() if vector is None else vector
    def copy(self):
        return _gsl_vector_long_double_const_view(self.vector.copy())

class gsl_block_complex_long_double_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_complex_long_double_struct(self.size, self.data)

class gsl_vector_complex_long_double(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_complex_long_double(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_complex_long_double_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_complex_long_double() if vector is None else vector
    def copy(self):
        return _gsl_vector_complex_long_double_view(self.vector.copy())

class _gsl_vector_complex_long_double_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_complex_long_double() if vector is None else vector
    def copy(self):
        return _gsl_vector_complex_long_double_const_view(self.vector.copy())

class gsl_block_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_struct(self.size, self.data)

class gsl_vector(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector() if vector is None else vector
    def copy(self):
        return _gsl_vector_view(self.vector.copy())

class _gsl_vector_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector() if vector is None else vector
    def copy(self):
        return _gsl_vector_const_view(self.vector.copy())

class gsl_block_complex_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_complex_struct(self.size, self.data)

class gsl_vector_complex(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_complex(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_complex_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_complex() if vector is None else vector
    def copy(self):
        return _gsl_vector_complex_view(self.vector.copy())

class _gsl_vector_complex_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_complex() if vector is None else vector
    def copy(self):
        return _gsl_vector_complex_const_view(self.vector.copy())

class gsl_block_float_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_float_struct(self.size, self.data)

class gsl_vector_float(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_float(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_float_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_float() if vector is None else vector
    def copy(self):
        return _gsl_vector_float_view(self.vector.copy())

class _gsl_vector_float_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_float() if vector is None else vector
    def copy(self):
        return _gsl_vector_float_const_view(self.vector.copy())

class gsl_block_complex_float_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_complex_float_struct(self.size, self.data)

class gsl_vector_complex_float(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_complex_float(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_complex_float_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_complex_float() if vector is None else vector
    def copy(self):
        return _gsl_vector_complex_float_view(self.vector.copy())

class _gsl_vector_complex_float_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_complex_float() if vector is None else vector
    def copy(self):
        return _gsl_vector_complex_float_const_view(self.vector.copy())

class gsl_block_ulong_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_ulong_struct(self.size, self.data)

class gsl_vector_ulong(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_ulong(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_ulong_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_ulong() if vector is None else vector
    def copy(self):
        return _gsl_vector_ulong_view(self.vector.copy())

class _gsl_vector_ulong_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_ulong() if vector is None else vector
    def copy(self):
        return _gsl_vector_ulong_const_view(self.vector.copy())

class gsl_block_long_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_long_struct(self.size, self.data)

class gsl_vector_long(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_long(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_long_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_long() if vector is None else vector
    def copy(self):
        return _gsl_vector_long_view(self.vector.copy())

class _gsl_vector_long_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_long() if vector is None else vector
    def copy(self):
        return _gsl_vector_long_const_view(self.vector.copy())

class gsl_block_uint_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_uint_struct(self.size, self.data)

class gsl_vector_uint(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_uint(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_uint_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_uint() if vector is None else vector
    def copy(self):
        return _gsl_vector_uint_view(self.vector.copy())

class _gsl_vector_uint_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_uint() if vector is None else vector
    def copy(self):
        return _gsl_vector_uint_const_view(self.vector.copy())

class gsl_block_int_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_int_struct(self.size, self.data)

class gsl_vector_int(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_int(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_int_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_int() if vector is None else vector
    def copy(self):
        return _gsl_vector_int_view(self.vector.copy())

class _gsl_vector_int_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_int() if vector is None else vector
    def copy(self):
        return _gsl_vector_int_const_view(self.vector.copy())

class gsl_block_ushort_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_ushort_struct(self.size, self.data)

class gsl_vector_ushort(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_ushort(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_ushort_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_ushort() if vector is None else vector
    def copy(self):
        return _gsl_vector_ushort_view(self.vector.copy())

class _gsl_vector_ushort_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_ushort() if vector is None else vector
    def copy(self):
        return _gsl_vector_ushort_const_view(self.vector.copy())

class gsl_block_short_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_short_struct(self.size, self.data)

class gsl_vector_short(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_short(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_short_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_short() if vector is None else vector
    def copy(self):
        return _gsl_vector_short_view(self.vector.copy())

class _gsl_vector_short_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_short() if vector is None else vector
    def copy(self):
        return _gsl_vector_short_const_view(self.vector.copy())

class gsl_block_uchar_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_uchar_struct(self.size, self.data)

class gsl_vector_uchar(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_uchar(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_uchar_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_uchar() if vector is None else vector
    def copy(self):
        return _gsl_vector_uchar_view(self.vector.copy())

class _gsl_vector_uchar_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_uchar() if vector is None else vector
    def copy(self):
        return _gsl_vector_uchar_const_view(self.vector.copy())

class gsl_block_char_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_block_char_struct(self.size, self.data)

class gsl_vector_char(_Struct):
    __slots__ = ('size', 'stride', 'data', 'block', 'owner')
    def __init__(self, size=0, stride=0, data=None, block=None, owner=0):
        self.size = size
        self.stride = stride
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_vector_char(self.size, self.stride, self.data, self.block, self.owner)

class _gsl_vector_char_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_char() if vector is None else vector
    def copy(self):
        return _gsl_vector_char_view(self.vector.copy())

class _gsl_vector_char_const_view(_Struct):
    __slots__ = ('vector',)
    def __init__(self, vector=None):
        self.vector = gsl_vector_char() if vector is None else vector
    def copy(self):
        return _gsl_vector_char_const_view(self.vector.copy())

class gsl_matrix_complex_long_double(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_complex_long_double(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_complex_long_double_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_complex_long_double() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_complex_long_double_view(self.matrix.copy())

class _gsl_matrix_complex_long_double_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_complex_long_double() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_complex_long_double_const_view(self.matrix.copy())

class gsl_matrix_complex(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_complex(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_complex_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_complex() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_complex_view(self.matrix.copy())

class _gsl_matrix_complex_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_complex() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_complex_const_view(self.matrix.copy())

class gsl_matrix_complex_float(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_complex_float(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_complex_float_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_complex_float() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_complex_float_view(self.matrix.copy())

class _gsl_matrix_complex_float_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_complex_float() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_complex_float_const_view(self.matrix.copy())

class gsl_matrix_long_double(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_long_double(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_long_double_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_long_double() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_long_double_view(self.matrix.copy())

class _gsl_matrix_long_double_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_long_double() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_long_double_const_view(self.matrix.copy())

class gsl_matrix(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_view(self.matrix.copy())

class _gsl_matrix_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_const_view(self.matrix.copy())

class gsl_matrix_float(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_float(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_float_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_float() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_float_view(self.matrix.copy())

class _gsl_matrix_float_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_float() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_float_const_view(self.matrix.copy())

class gsl_matrix_ulong(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_ulong(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_ulong_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_ulong() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_ulong_view(self.matrix.copy())

class _gsl_matrix_ulong_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_ulong() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_ulong_const_view(self.matrix.copy())

class gsl_matrix_long(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_long(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_long_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_long() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_long_view(self.matrix.copy())

class _gsl_matrix_long_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_long() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_long_const_view(self.matrix.copy())

class gsl_matrix_uint(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_uint(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_uint_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_uint() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_uint_view(self.matrix.copy())

class _gsl_matrix_uint_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_uint() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_uint_const_view(self.matrix.copy())

class gsl_matrix_int(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_int(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_int_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_int() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_int_view(self.matrix.copy())

class _gsl_matrix_int_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_int() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_int_const_view(self.matrix.copy())

class gsl_matrix_ushort(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_ushort(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_ushort_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_ushort() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_ushort_view(self.matrix.copy())

class _gsl_matrix_ushort_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_ushort() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_ushort_const_view(self.matrix.copy())

class gsl_matrix_short(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_short(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_short_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_short() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_short_view(self.matrix.copy())

class _gsl_matrix_short_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_short() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_short_const_view(self.matrix.copy())

class gsl_matrix_uchar(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_uchar(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_uchar_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_uchar() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_uchar_view(self.matrix.copy())

class _gsl_matrix_uchar_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_uchar() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_uchar_const_view(self.matrix.copy())

class gsl_matrix_char(_Struct):
    __slots__ = ('size1', 'size2', 'tda', 'data', 'block', 'owner')
    def __init__(self, size1=0, size2=0, tda=0, data=None, block=None, owner=0):
        self.size1 = size1
        self.size2 = size2
        self.tda = tda
        self.data = data
        self.block = block
        self.owner = owner
    def copy(self):
        return gsl_matrix_char(self.size1, self.size2, self.tda, self.data, self.block, self.owner)

class _gsl_matrix_char_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_char() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_char_view(self.matrix.copy())

class _gsl_matrix_char_const_view(_Struct):
    __slots__ = ('matrix',)
    def __init__(self, matrix=None):
        self.matrix = gsl_matrix_char() if matrix is None else matrix
    def copy(self):
        return _gsl_matrix_char_const_view(self.matrix.copy())

class gsl_bspline_workspace(_Struct):
    __slots__ = ('spline_order', 'nbreak', 'ncontrol', 'knots', 'deltal', 'deltar', 'B', 'XTX', 'R', 'work', 'A', 'dB', 'icache')
    def __init__(self, spline_order=0, nbreak=0, ncontrol=0, knots=None, deltal=None, deltar=None, B=None, XTX=None, R=None, work=None, A=None, dB=None, icache=0):
        self.spline_order = spline_order
        self.nbreak = nbreak
        self.ncontrol = ncontrol
        self.knots = knots
        self.deltal = deltal
        self.deltar = deltar
        self.B = B
        self.XTX = XTX
        self.R = R
        self.work = work
        self.A = A
        self.dB = dB
        self.icache = icache
    def copy(self):
        return gsl_bspline_workspace(self.spline_order, self.nbreak, self.ncontrol, self.knots, self.deltal, self.deltar, self.B, self.XTX, self.R, self.work, self.A, self.dB, self.icache)

class gsl_permutation_struct(_Struct):
    __slots__ = ('size', 'data')
    def __init__(self, size=0, data=None):
        self.size = size
        self.data = data
    def copy(self):
        return gsl_permutation_struct(self.size, self.data)

class gsl_integration_workspace(_Struct):
    __slots__ = ('limit', 'size', 'nrmax', 'i', 'maximum_level', 'alist', 'blist', 'rlist', 'elist', 'order', 'level')
    def __init__(self, limit=0, size=0, nrmax=0, i=0, maximum_level=0, alist=None, blist=None, rlist=None, elist=None, order=None, level=None):
        self.limit = limit
        self.size = size
        self.nrmax = nrmax
        self.i = i
        self.maximum_level = maximum_level
        self.alist = alist
        self.blist = blist
        self.rlist = rlist
        self.elist = elist
        self.order = order
        self.level = level
    def copy(self):
        return gsl_integration_workspace(self.limit, self.size, self.nrmax, self.i, self.maximum_level, self.alist, self.blist, self.rlist, self.elist, self.order, self.level)

class gsl_integration_qaws_table(_Struct):
    __slots__ = ('alpha', 'beta', 'mu', 'nu', 'ri', 'rj', 'rg', 'rh')
    def __init__(self, alpha=0.0, beta=0.0, mu=0, nu=0, ri=None, rj=None, rg=None, rh=None):
        self.alpha = alpha
        self.beta = beta
        self.mu = mu
        self.nu = nu
        self.ri = [0.0]*25 if ri is None else ri
        self.rj = [0.0]*25 if rj is None else rj
        self.rg = [0.0]*25 if rg is None else rg
        self.rh = [0.0]*25 if rh is None else rh
    def copy(self):
        return gsl_integration_qaws_table(self.alpha, self.beta, self.mu, self.nu, list(self.ri), list(self.rj), list(self.rg), list(self.rh))

class gsl_integration_qawo_table(_Struct):
    __slots__ = ('n', 'omega', 'L', 'par', 'sine', 'chebmo')
    def __init__(self, n=0, omega=0.0, L=0.0, par=0.0, sine=0, chebmo=None):
        self.n = n
        self.omega = omega
        self.L = L
        self.par = par
        self.sine = sine
        self.chebmo = chebmo
    def copy(self):
        return gsl_integration_qawo_table(self.n, self.omega, self.L, self.par, self.sine, self.chebmo)

class gsl_integration_glfixed_table(_Struct):
    __slots__ = ('n', 'x', 'w', 'precomputed')
    def __init__(self, n=0, x=None, w=None, precomputed=0):
        self.n = n
        self.x = x
        self.w = w
        self.precomputed = precomputed
    def copy(self):
        return gsl_integration_glfixed_table(self.n, self.x, self.w, self.precomputed)

class gsl_integration_cquad_ival(_Struct):
    __slots__ = ('a', 'b', 'c', 'fx', 'igral', 'err', 'depth', 'rdepth', 'ndiv')
    def __init__(self, a=0.0, b=0.0, c=None, fx=None, igral=0.0, err=0.0, depth=0, rdepth=0, ndiv=0):
        self.a = a
        self.b = b
        self.c = [0.0]*64 if c is None else c
        self.fx = [0.0]*33 if fx is None else fx
        self.igral = igral
        self.err = err
        self.depth = depth
        self.rdepth = rdepth
        self.ndiv = ndiv
    def copy(self):
        return gsl_integration_cquad_ival(self.a, self.b, list(self.c), list(self.fx), self.igral, self.err, self.depth, self.rdepth, self.ndiv)

class gsl_integration_cquad_workspace(_Struct):
    __slots__ = ('size', 'ivals', 'heap')
    def __init__(self, size=0, ivals=None, heap=None):
        self.size = size
        self.ivals = ivals
        self.heap = heap
    def copy(self):
        return gsl_integration_cquad_workspace(self.size, self.ivals, self.heap)

class gsl_integration_romberg_workspace(_Struct):
    __slots__ = ('n', 'work1', 'work2')
    def __init__(self, n=0, work1=None, work2=None):
        self.n = n
        self.work1 = work1
        self.work2 = work2
    def copy(self):
        return gsl_integration_romberg_workspace(self.n, self.work1, self.work2)

class gsl_integration_fixed_params(_Struct):
    __slots__ = ('alpha', 'beta', 'a', 'b', 'zemu', 'shft', 'slp', 'al', 'be')
    def __init__(self, alpha=0.0, beta=0.0, a=0.0, b=0.0, zemu=0.0, shft=0.0, slp=0.0, al=0.0, be=0.0):
        self.alpha = alpha
        self.beta = beta
        self.a = a
        self.b = b
        self.zemu = zemu
        self.shft = shft
        self.slp = slp
        self.al = al
        self.be = be
    def copy(self):
        return gsl_integration_fixed_params(self.alpha, self.beta, self.a, self.b, self.zemu, self.shft, self.slp, self.al, self.be)

class gsl_integration_fixed_type(_Struct):
    __slots__ = ('check', 'init')
    def __init__(self, check=None, init=None):
        self.check = check
        self.init = init
    def copy(self):
        return gsl_integration_fixed_type(self.check, self.init)

class gsl_integration_fixed_workspace(_Struct):
    __slots__ = ('n', 'weights', 'x', 'diag', 'subdiag', 'type_')
    def __init__(self, n=0, weights=None, x=None, diag=None, subdiag=None, type_=None):
        self.n = n
        self.weights = weights
        self.x = x
        self.diag = diag
        self.subdiag = subdiag
        self.type_ = type_
    def copy(self):
        return gsl_integration_fixed_workspace(self.n, self.weights, self.x, self.diag, self.subdiag, self.type_)

class gsl_integration_lebedev_workspace(_Struct):
    __slots__ = ('n', 'weights', 'x', 'y', 'z', 'theta', 'phi')
    def __init__(self, n=0, weights=None, x=None, y=None, z=None, theta=None, phi=None):
        self.n = n
        self.weights = weights
        self.x = x
        self.y = y
        self.z = z
        self.theta = theta
        self.phi = phi
    def copy(self):
        return gsl_integration_lebedev_workspace(self.n, self.weights, self.x, self.y, self.z, self.theta, self.phi)

class gsl_poly_complex_workspace(_Struct):
    __slots__ = ('nc', 'matrix')
    def __init__(self, nc=0, matrix=None):
        self.nc = nc
        self.matrix = matrix
    def copy(self):
        return gsl_poly_complex_workspace(self.nc, self.matrix)

class gsl_sf_result_struct(_Struct):
    __slots__ = ('val', 'err')
    def __init__(self, val=0.0, err=0.0):
        self.val = val
        self.err = err
    def copy(self):
        return gsl_sf_result_struct(self.val, self.err)

class gsl_sf_result_e10_struct(_Struct):
    __slots__ = ('val', 'err', 'e10')
    def __init__(self, val=0.0, err=0.0, e10=0):
        self.val = val
        self.err = err
        self.e10 = e10
    def copy(self):
        return gsl_sf_result_e10_struct(self.val, self.err, self.e10)

class gsl_rng_type(_Struct):
    __slots__ = ('name', 'max_', 'min_', 'size', 'set_', 'get', 'get_double')
    def __init__(self, name=None, max_=0, min_=0, size=0, set_=None, get=None, get_double=None):
        self.name = name
        self.max_ = max_
        self.min_ = min_
        self.size = size
        self.set_ = set_
        self.get = get
        self.get_double = get_double
    def copy(self):
        return gsl_rng_type(self.name, self.max_, self.min_, self.size, self.set_, self.get, self.get_double)

class gsl_rng(_Struct):
    __slots__ = ('type_', 'state')
    def __init__(self, type_=None, state=None):
        self.type_ = type_
        self.state = state
    def copy(self):
        return gsl_rng(self.type_, self.state)

class gsl_ran_discrete_t(_Struct):
    __slots__ = ('K', 'A', 'F')
    def __init__(self, K=0, A=None, F=None):
        self.K = K
        self.A = A
        self.F = F
    def copy(self):
        return gsl_ran_discrete_t(self.K, self.A, self.F)

class gsl_cheb_series_struct(_Struct):
    __slots__ = ('c', 'order', 'a', 'b', 'order_sp', 'f')
    def __init__(self, c=None, order=0, a=0.0, b=0.0, order_sp=0, f=None):
        self.c = c
        self.order = order
        self.a = a
        self.b = b
        self.order_sp = order_sp
        self.f = f
    def copy(self):
        return gsl_cheb_series_struct(self.c, self.order, self.a, self.b, self.order_sp, self.f)

class gsl_combination_struct(_Struct):
    __slots__ = ('n', 'k', 'data')
    def __init__(self, n=0, k=0, data=None):
        self.n = n
        self.k = k
        self.data = data
    def copy(self):
        return gsl_combination_struct(self.n, self.k, self.data)

class gsl_dd(_Struct):
    __slots__ = ('hi', 'lo')
    def __init__(self, hi=0.0, lo=0.0):
        self.hi = hi
        self.lo = lo
    def copy(self):
        return gsl_dd(self.hi, self.lo)

class gsl_deriv_parameters(_Struct):
    __slots__ = ('deriv_order', 'method_order', 'stencil_type', 'romberg_terms', 'filter', 'step_policy', 'min_step', 'max_step', 'nstep', 'scales', 'flags')
    def __init__(self, deriv_order=0, method_order=0, stencil_type=0, romberg_terms=0, filter=0, step_policy=0, min_step=0.0, max_step=0.0, nstep=0, scales=None, flags=0):
        self.deriv_order = deriv_order
        self.method_order = method_order
        self.stencil_type = stencil_type
        self.romberg_terms = romberg_terms
        self.filter = filter
        self.step_policy = step_policy
        self.min_step = min_step
        self.max_step = max_step
        self.nstep = nstep
        self.scales = scales
        self.flags = flags
    def copy(self):
        return gsl_deriv_parameters(self.deriv_order, self.method_order, self.stencil_type, self.romberg_terms, self.filter, self.step_policy, self.min_step, self.max_step, self.nstep, self.scales, self.flags)

class gsl_deriv_vec_function(_Struct):
    __slots__ = ('f', 'n', 'm', 'params')
    def __init__(self, f=None, n=0, m=0, params=None):
        self.f = f
        self.n = n
        self.m = m
        self.params = params
    def copy(self):
        return gsl_deriv_vec_function(self.f, self.n, self.m, self.params)

class gsl_deriv_jacobian_workspace(_Struct):
    __slots__ = ('params', 'nrows', 'ncols', 'h', 'step_ratio', 'nstep', 'stencil', 'stencil_size', 'fornberg_weights', 'unit_weights', 'der_init', 'err_init', 'work2l', 'workn', 'nromb', 'romb_state', 'der_romb', 'err_romb')
    def __init__(self, params=None, nrows=0, ncols=0, h=None, step_ratio=0.0, nstep=0, stencil=None, stencil_size=0, fornberg_weights=None, unit_weights=None, der_init=None, err_init=None, work2l=None, workn=None, nromb=0, romb_state=None, der_romb=None, err_romb=None):
        self.params = gsl_deriv_parameters() if params is None else params
        self.nrows = nrows
        self.ncols = ncols
        self.h = [0.0]*100 if h is None else h
        self.step_ratio = step_ratio
        self.nstep = nstep
        self.stencil = [0.0]*20 if stencil is None else stencil
        self.stencil_size = stencil_size
        self.fornberg_weights = [0.0]*220 if fornberg_weights is None else fornberg_weights
        self.unit_weights = _gsl_vector_view() if unit_weights is None else unit_weights
        self.der_init = der_init
        self.err_init = err_init
        self.work2l = work2l
        self.workn = workn
        self.nromb = nromb
        self.romb_state = romb_state
        self.der_romb = der_romb
        self.err_romb = err_romb
    def copy(self):
        return gsl_deriv_jacobian_workspace(self.params.copy(), self.nrows, self.ncols, list(self.h), self.step_ratio, self.nstep, list(self.stencil), self.stencil_size, list(self.fornberg_weights), self.unit_weights.copy(), self.der_init, self.err_init, self.work2l, self.workn, self.nromb, self.romb_state, self.der_romb, self.err_romb)

class gsl_deriv_cand_t(_Struct):
    __slots__ = ('nkeep', 'index')
    def __init__(self, nkeep=0, index=None):
        self.nkeep = nkeep
        self.index = [0]*100 if index is None else index
    def copy(self):
        return gsl_deriv_cand_t(self.nkeep, list(self.index))

class gsl_deriv_diag(_Struct):
    __slots__ = ('params', 'h', 'step_ratio', 'nstep', 'stencil', 'stencil_size', 'fornberg_weights', 'x', 'der_init', 'err_init', 'der_romb', 'err_romb', 'nromb', 'cand', 'der_select', 'err_select', 'step_select', 'flags')
    def __init__(self, params=None, h=None, step_ratio=0.0, nstep=0, stencil=None, stencil_size=0, fornberg_weights=None, x=0.0, der_init=None, err_init=None, der_romb=None, err_romb=None, nromb=0, cand=None, der_select=0.0, err_select=0.0, step_select=0.0, flags=0):
        self.params = gsl_deriv_parameters() if params is None else params
        self.h = [0.0]*100 if h is None else h
        self.step_ratio = step_ratio
        self.nstep = nstep
        self.stencil = [0.0]*20 if stencil is None else stencil
        self.stencil_size = stencil_size
        self.fornberg_weights = [0.0]*220 if fornberg_weights is None else fornberg_weights
        self.x = x
        self.der_init = [0.0]*100 if der_init is None else der_init
        self.err_init = [0.0]*100 if err_init is None else err_init
        self.der_romb = [0.0]*100 if der_romb is None else der_romb
        self.err_romb = [0.0]*100 if err_romb is None else err_romb
        self.nromb = nromb
        self.cand = gsl_deriv_cand_t() if cand is None else cand
        self.der_select = der_select
        self.err_select = err_select
        self.step_select = step_select
        self.flags = flags
    def copy(self):
        return gsl_deriv_diag(self.params.copy(), list(self.h), self.step_ratio, self.nstep, list(self.stencil), self.stencil_size, list(self.fornberg_weights), self.x, list(self.der_init), list(self.err_init), list(self.der_romb), list(self.err_romb), self.nromb, self.cand.copy(), self.der_select, self.err_select, self.step_select, self.flags)

class gsl_deriv_function(_Struct):
    __slots__ = ('f', 'n', 'params')
    def __init__(self, f=None, n=0, params=None):
        self.f = f
        self.n = n
        self.params = params
    def copy(self):
        return gsl_deriv_function(self.f, self.n, self.params)

class gsl_dht_struct(_Struct):
    __slots__ = ('size', 'nu', 'xmax', 'kmax', 'j', 'Jjj', 'J2')
    def __init__(self, size=0, nu=0.0, xmax=0.0, kmax=0.0, j=None, Jjj=None, J2=None):
        self.size = size
        self.nu = nu
        self.xmax = xmax
        self.kmax = kmax
        self.j = j
        self.Jjj = Jjj
        self.J2 = J2
    def copy(self):
        return gsl_dht_struct(self.size, self.nu, self.xmax, self.kmax, self.j, self.Jjj, self.J2)

class gsl_eigen_symm_workspace(_Struct):
    __slots__ = ('size', 'd', 'sd')
    def __init__(self, size=0, d=None, sd=None):
        self.size = size
        self.d = d
        self.sd = sd
    def copy(self):
        return gsl_eigen_symm_workspace(self.size, self.d, self.sd)

class gsl_eigen_symmv_workspace(_Struct):
    __slots__ = ('size', 'd', 'sd', 'gc', 'gs')
    def __init__(self, size=0, d=None, sd=None, gc=None, gs=None):
        self.size = size
        self.d = d
        self.sd = sd
        self.gc = gc
        self.gs = gs
    def copy(self):
        return gsl_eigen_symmv_workspace(self.size, self.d, self.sd, self.gc, self.gs)

class gsl_eigen_herm_workspace(_Struct):
    __slots__ = ('size', 'd', 'sd', 'tau')
    def __init__(self, size=0, d=None, sd=None, tau=None):
        self.size = size
        self.d = d
        self.sd = sd
        self.tau = tau
    def copy(self):
        return gsl_eigen_herm_workspace(self.size, self.d, self.sd, self.tau)

class gsl_eigen_hermv_workspace(_Struct):
    __slots__ = ('size', 'd', 'sd', 'tau', 'gc', 'gs')
    def __init__(self, size=0, d=None, sd=None, tau=None, gc=None, gs=None):
        self.size = size
        self.d = d
        self.sd = sd
        self.tau = tau
        self.gc = gc
        self.gs = gs
    def copy(self):
        return gsl_eigen_hermv_workspace(self.size, self.d, self.sd, self.tau, self.gc, self.gs)

class gsl_eigen_francis_workspace(_Struct):
    __slots__ = ('size', 'max_iterations', 'n_iter', 'n_evals', 'compute_t', 'H', 'Z')
    def __init__(self, size=0, max_iterations=0, n_iter=0, n_evals=0, compute_t=0, H=None, Z=None):
        self.size = size
        self.max_iterations = max_iterations
        self.n_iter = n_iter
        self.n_evals = n_evals
        self.compute_t = compute_t
        self.H = H
        self.Z = Z
    def copy(self):
        return gsl_eigen_francis_workspace(self.size, self.max_iterations, self.n_iter, self.n_evals, self.compute_t, self.H, self.Z)

class gsl_eigen_nonsymm_workspace(_Struct):
    __slots__ = ('size', 'diag', 'tau', 'Z', 'do_balance', 'n_evals', 'francis_workspace_p')
    def __init__(self, size=0, diag=None, tau=None, Z=None, do_balance=0, n_evals=0, francis_workspace_p=None):
        self.size = size
        self.diag = diag
        self.tau = tau
        self.Z = Z
        self.do_balance = do_balance
        self.n_evals = n_evals
        self.francis_workspace_p = francis_workspace_p
    def copy(self):
        return gsl_eigen_nonsymm_workspace(self.size, self.diag, self.tau, self.Z, self.do_balance, self.n_evals, self.francis_workspace_p)

class gsl_eigen_nonsymmv_workspace(_Struct):
    __slots__ = ('size', 'work', 'work2', 'work3', 'Z', 'nonsymm_workspace_p')
    def __init__(self, size=0, work=None, work2=None, work3=None, Z=None, nonsymm_workspace_p=None):
        self.size = size
        self.work = work
        self.work2 = work2
        self.work3 = work3
        self.Z = Z
        self.nonsymm_workspace_p = nonsymm_workspace_p
    def copy(self):
        return gsl_eigen_nonsymmv_workspace(self.size, self.work, self.work2, self.work3, self.Z, self.nonsymm_workspace_p)

class gsl_eigen_gensymm_workspace(_Struct):
    __slots__ = ('size', 'symm_workspace_p')
    def __init__(self, size=0, symm_workspace_p=None):
        self.size = size
        self.symm_workspace_p = symm_workspace_p
    def copy(self):
        return gsl_eigen_gensymm_workspace(self.size, self.symm_workspace_p)

class gsl_eigen_gensymmv_workspace(_Struct):
    __slots__ = ('size', 'symmv_workspace_p')
    def __init__(self, size=0, symmv_workspace_p=None):
        self.size = size
        self.symmv_workspace_p = symmv_workspace_p
    def copy(self):
        return gsl_eigen_gensymmv_workspace(self.size, self.symmv_workspace_p)

class gsl_eigen_genherm_workspace(_Struct):
    __slots__ = ('size', 'herm_workspace_p')
    def __init__(self, size=0, herm_workspace_p=None):
        self.size = size
        self.herm_workspace_p = herm_workspace_p
    def copy(self):
        return gsl_eigen_genherm_workspace(self.size, self.herm_workspace_p)

class gsl_eigen_genhermv_workspace(_Struct):
    __slots__ = ('size', 'hermv_workspace_p')
    def __init__(self, size=0, hermv_workspace_p=None):
        self.size = size
        self.hermv_workspace_p = hermv_workspace_p
    def copy(self):
        return gsl_eigen_genhermv_workspace(self.size, self.hermv_workspace_p)

class gsl_eigen_gen_workspace(_Struct):
    __slots__ = ('size', 'work', 'n_evals', 'max_iterations', 'n_iter', 'eshift', 'needtop', 'atol', 'btol', 'ascale', 'bscale', 'H', 'R', 'compute_s', 'compute_t', 'Q', 'Z')
    def __init__(self, size=0, work=None, n_evals=0, max_iterations=0, n_iter=0, eshift=0.0, needtop=0, atol=0.0, btol=0.0, ascale=0.0, bscale=0.0, H=None, R=None, compute_s=0, compute_t=0, Q=None, Z=None):
        self.size = size
        self.work = work
        self.n_evals = n_evals
        self.max_iterations = max_iterations
        self.n_iter = n_iter
        self.eshift = eshift
        self.needtop = needtop
        self.atol = atol
        self.btol = btol
        self.ascale = ascale
        self.bscale = bscale
        self.H = H
        self.R = R
        self.compute_s = compute_s
        self.compute_t = compute_t
        self.Q = Q
        self.Z = Z
    def copy(self):
        return gsl_eigen_gen_workspace(self.size, self.work, self.n_evals, self.max_iterations, self.n_iter, self.eshift, self.needtop, self.atol, self.btol, self.ascale, self.bscale, self.H, self.R, self.compute_s, self.compute_t, self.Q, self.Z)

class gsl_eigen_genv_workspace(_Struct):
    __slots__ = ('size', 'work1', 'work2', 'work3', 'work4', 'work5', 'work6', 'Q', 'Z', 'gen_workspace_p')
    def __init__(self, size=0, work1=None, work2=None, work3=None, work4=None, work5=None, work6=None, Q=None, Z=None, gen_workspace_p=None):
        self.size = size
        self.work1 = work1
        self.work2 = work2
        self.work3 = work3
        self.work4 = work4
        self.work5 = work5
        self.work6 = work6
        self.Q = Q
        self.Z = Z
        self.gen_workspace_p = gen_workspace_p
    def copy(self):
        return gsl_eigen_genv_workspace(self.size, self.work1, self.work2, self.work3, self.work4, self.work5, self.work6, self.Q, self.Z, self.gen_workspace_p)

class gsl_fft_complex_wavetable(_Struct):
    __slots__ = ('n', 'nf', 'factor', 'twiddle', 'trig')
    def __init__(self, n=0, nf=0, factor=None, twiddle=None, trig=None):
        self.n = n
        self.nf = nf
        self.factor = [0]*64 if factor is None else factor
        self.twiddle = [None]*64 if twiddle is None else twiddle
        self.trig = trig
    def copy(self):
        return gsl_fft_complex_wavetable(self.n, self.nf, list(self.factor), list(self.twiddle), self.trig)

class gsl_fft_complex_workspace(_Struct):
    __slots__ = ('n', 'scratch')
    def __init__(self, n=0, scratch=None):
        self.n = n
        self.scratch = scratch
    def copy(self):
        return gsl_fft_complex_workspace(self.n, self.scratch)

class gsl_fft_complex_wavetable_float(_Struct):
    __slots__ = ('n', 'nf', 'factor', 'twiddle', 'trig')
    def __init__(self, n=0, nf=0, factor=None, twiddle=None, trig=None):
        self.n = n
        self.nf = nf
        self.factor = [0]*64 if factor is None else factor
        self.twiddle = [None]*64 if twiddle is None else twiddle
        self.trig = trig
    def copy(self):
        return gsl_fft_complex_wavetable_float(self.n, self.nf, list(self.factor), list(self.twiddle), self.trig)

class gsl_fft_complex_workspace_float(_Struct):
    __slots__ = ('n', 'scratch')
    def __init__(self, n=0, scratch=None):
        self.n = n
        self.scratch = scratch
    def copy(self):
        return gsl_fft_complex_workspace_float(self.n, self.scratch)

class gsl_fft_real_wavetable(_Struct):
    __slots__ = ('n', 'nf', 'factor', 'twiddle', 'trig')
    def __init__(self, n=0, nf=0, factor=None, twiddle=None, trig=None):
        self.n = n
        self.nf = nf
        self.factor = [0]*64 if factor is None else factor
        self.twiddle = [None]*64 if twiddle is None else twiddle
        self.trig = trig
    def copy(self):
        return gsl_fft_real_wavetable(self.n, self.nf, list(self.factor), list(self.twiddle), self.trig)

class gsl_fft_real_workspace(_Struct):
    __slots__ = ('n', 'scratch')
    def __init__(self, n=0, scratch=None):
        self.n = n
        self.scratch = scratch
    def copy(self):
        return gsl_fft_real_workspace(self.n, self.scratch)

class gsl_fft_halfcomplex_wavetable(_Struct):
    __slots__ = ('n', 'nf', 'factor', 'twiddle', 'trig')
    def __init__(self, n=0, nf=0, factor=None, twiddle=None, trig=None):
        self.n = n
        self.nf = nf
        self.factor = [0]*64 if factor is None else factor
        self.twiddle = [None]*64 if twiddle is None else twiddle
        self.trig = trig
    def copy(self):
        return gsl_fft_halfcomplex_wavetable(self.n, self.nf, list(self.factor), list(self.twiddle), self.trig)

class gsl_fft_real_wavetable_float(_Struct):
    __slots__ = ('n', 'nf', 'factor', 'twiddle', 'trig')
    def __init__(self, n=0, nf=0, factor=None, twiddle=None, trig=None):
        self.n = n
        self.nf = nf
        self.factor = [0]*64 if factor is None else factor
        self.twiddle = [None]*64 if twiddle is None else twiddle
        self.trig = trig
    def copy(self):
        return gsl_fft_real_wavetable_float(self.n, self.nf, list(self.factor), list(self.twiddle), self.trig)

class gsl_fft_real_workspace_float(_Struct):
    __slots__ = ('n', 'scratch')
    def __init__(self, n=0, scratch=None):
        self.n = n
        self.scratch = scratch
    def copy(self):
        return gsl_fft_real_workspace_float(self.n, self.scratch)

class gsl_fft_halfcomplex_wavetable_float(_Struct):
    __slots__ = ('n', 'nf', 'factor', 'twiddle', 'trig')
    def __init__(self, n=0, nf=0, factor=None, twiddle=None, trig=None):
        self.n = n
        self.nf = nf
        self.factor = [0]*64 if factor is None else factor
        self.twiddle = [None]*64 if twiddle is None else twiddle
        self.trig = trig
    def copy(self):
        return gsl_fft_halfcomplex_wavetable_float(self.n, self.nf, list(self.factor), list(self.twiddle), self.trig)

class gsl_movstat_accum(_Struct):
    __slots__ = ('size', 'init', 'insert', 'delete_oldest', 'get')
    def __init__(self, size=None, init=None, insert=None, delete_oldest=None, get=None):
        self.size = size
        self.init = init
        self.insert = insert
        self.delete_oldest = delete_oldest
        self.get = get
    def copy(self):
        return gsl_movstat_accum(self.size, self.init, self.insert, self.delete_oldest, self.get)

class gsl_movstat_function(_Struct):
    __slots__ = ('function', 'params')
    def __init__(self, function=None, params=None):
        self.function = function
        self.params = params
    def copy(self):
        return gsl_movstat_function(self.function, self.params)

class gsl_movstat_workspace(_Struct):
    __slots__ = ('H', 'J', 'K', 'work', 'state', 'state_size')
    def __init__(self, H=0, J=0, K=0, work=None, state=None, state_size=0):
        self.H = H
        self.J = J
        self.K = K
        self.work = work
        self.state = state
        self.state_size = state_size
    def copy(self):
        return gsl_movstat_workspace(self.H, self.J, self.K, self.work, self.state, self.state_size)

class gsl_filter_gaussian_workspace(_Struct):
    __slots__ = ('K', 'kernel', 'movstat_workspace_p')
    def __init__(self, K=0, kernel=None, movstat_workspace_p=None):
        self.K = K
        self.kernel = kernel
        self.movstat_workspace_p = movstat_workspace_p
    def copy(self):
        return gsl_filter_gaussian_workspace(self.K, self.kernel, self.movstat_workspace_p)

class gsl_filter_median_workspace(_Struct):
    __slots__ = ('movstat_workspace_p',)
    def __init__(self, movstat_workspace_p=None):
        self.movstat_workspace_p = movstat_workspace_p
    def copy(self):
        return gsl_filter_median_workspace(self.movstat_workspace_p)

class gsl_filter_rmedian_workspace(_Struct):
    __slots__ = ('H', 'K', 'state', 'window', 'minmaxacc', 'movstat_workspace_p')
    def __init__(self, H=0, K=0, state=None, window=None, minmaxacc=None, movstat_workspace_p=None):
        self.H = H
        self.K = K
        self.state = state
        self.window = window
        self.minmaxacc = minmaxacc
        self.movstat_workspace_p = movstat_workspace_p
    def copy(self):
        return gsl_filter_rmedian_workspace(self.H, self.K, self.state, self.window, self.minmaxacc, self.movstat_workspace_p)

class gsl_filter_impulse_workspace(_Struct):
    __slots__ = ('movstat_workspace_p',)
    def __init__(self, movstat_workspace_p=None):
        self.movstat_workspace_p = movstat_workspace_p
    def copy(self):
        return gsl_filter_impulse_workspace(self.movstat_workspace_p)

class gsl_histogram(_Struct):
    __slots__ = ('n', 'range_', 'bin')
    def __init__(self, n=0, range_=None, bin=None):
        self.n = n
        self.range_ = range_
        self.bin = bin
    def copy(self):
        return gsl_histogram(self.n, self.range_, self.bin)

class gsl_histogram_pdf(_Struct):
    __slots__ = ('n', 'range_', 'sum')
    def __init__(self, n=0, range_=None, sum=None):
        self.n = n
        self.range_ = range_
        self.sum = sum
    def copy(self):
        return gsl_histogram_pdf(self.n, self.range_, self.sum)

class gsl_histogram2d(_Struct):
    __slots__ = ('nx', 'ny', 'xrange', 'yrange', 'bin')
    def __init__(self, nx=0, ny=0, xrange=None, yrange=None, bin=None):
        self.nx = nx
        self.ny = ny
        self.xrange = xrange
        self.yrange = yrange
        self.bin = bin
    def copy(self):
        return gsl_histogram2d(self.nx, self.ny, self.xrange, self.yrange, self.bin)

class gsl_histogram2d_pdf(_Struct):
    __slots__ = ('nx', 'ny', 'xrange', 'yrange', 'sum')
    def __init__(self, nx=0, ny=0, xrange=None, yrange=None, sum=None):
        self.nx = nx
        self.ny = ny
        self.xrange = xrange
        self.yrange = yrange
        self.sum = sum
    def copy(self):
        return gsl_histogram2d_pdf(self.nx, self.ny, self.xrange, self.yrange, self.sum)

class gsl_interp_accel(_Struct):
    __slots__ = ('cache', 'miss_count', 'hit_count')
    def __init__(self, cache=0, miss_count=0, hit_count=0):
        self.cache = cache
        self.miss_count = miss_count
        self.hit_count = hit_count
    def copy(self):
        return gsl_interp_accel(self.cache, self.miss_count, self.hit_count)

class gsl_interp_type(_Struct):
    __slots__ = ('name', 'min_size', 'alloc', 'init', 'eval', 'eval_deriv', 'eval_deriv2', 'eval_integ', 'free')
    def __init__(self, name=None, min_size=0, alloc=None, init=None, eval=None, eval_deriv=None, eval_deriv2=None, eval_integ=None, free=None):
        self.name = name
        self.min_size = min_size
        self.alloc = alloc
        self.init = init
        self.eval = eval
        self.eval_deriv = eval_deriv
        self.eval_deriv2 = eval_deriv2
        self.eval_integ = eval_integ
        self.free = free
    def copy(self):
        return gsl_interp_type(self.name, self.min_size, self.alloc, self.init, self.eval, self.eval_deriv, self.eval_deriv2, self.eval_integ, self.free)

class gsl_interp(_Struct):
    __slots__ = ('type_', 'xmin', 'xmax', 'size', 'state')
    def __init__(self, type_=None, xmin=0.0, xmax=0.0, size=0, state=None):
        self.type_ = type_
        self.xmin = xmin
        self.xmax = xmax
        self.size = size
        self.state = state
    def copy(self):
        return gsl_interp(self.type_, self.xmin, self.xmax, self.size, self.state)

class gsl_interp2d_type(_Struct):
    __slots__ = ('name', 'min_size', 'alloc', 'init', 'eval', 'eval_deriv_x', 'eval_deriv_y', 'eval_deriv_xx', 'eval_deriv_xy', 'eval_deriv_yy', 'free')
    def __init__(self, name=None, min_size=0, alloc=None, init=None, eval=None, eval_deriv_x=None, eval_deriv_y=None, eval_deriv_xx=None, eval_deriv_xy=None, eval_deriv_yy=None, free=None):
        self.name = name
        self.min_size = min_size
        self.alloc = alloc
        self.init = init
        self.eval = eval
        self.eval_deriv_x = eval_deriv_x
        self.eval_deriv_y = eval_deriv_y
        self.eval_deriv_xx = eval_deriv_xx
        self.eval_deriv_xy = eval_deriv_xy
        self.eval_deriv_yy = eval_deriv_yy
        self.free = free
    def copy(self):
        return gsl_interp2d_type(self.name, self.min_size, self.alloc, self.init, self.eval, self.eval_deriv_x, self.eval_deriv_y, self.eval_deriv_xx, self.eval_deriv_xy, self.eval_deriv_yy, self.free)

class gsl_interp2d(_Struct):
    __slots__ = ('type_', 'xmin', 'xmax', 'ymin', 'ymax', 'xsize', 'ysize', 'state')
    def __init__(self, type_=None, xmin=0.0, xmax=0.0, ymin=0.0, ymax=0.0, xsize=0, ysize=0, state=None):
        self.type_ = type_
        self.xmin = xmin
        self.xmax = xmax
        self.ymin = ymin
        self.ymax = ymax
        self.xsize = xsize
        self.ysize = ysize
        self.state = state
    def copy(self):
        return gsl_interp2d(self.type_, self.xmin, self.xmax, self.ymin, self.ymax, self.xsize, self.ysize, self.state)

class gsl_spline(_Struct):
    __slots__ = ('interp', 'x', 'y', 'size')
    def __init__(self, interp=None, x=None, y=None, size=0):
        self.interp = interp
        self.x = x
        self.y = y
        self.size = size
    def copy(self):
        return gsl_spline(self.interp, self.x, self.y, self.size)

class gsl_spline2d(_Struct):
    __slots__ = ('interp_object', 'xarr', 'yarr', 'zarr')
    def __init__(self, interp_object=None, xarr=None, yarr=None, zarr=None):
        self.interp_object = gsl_interp2d() if interp_object is None else interp_object
        self.xarr = xarr
        self.yarr = yarr
        self.zarr = zarr
    def copy(self):
        return gsl_spline2d(self.interp_object.copy(), self.xarr, self.yarr, self.zarr)

class gsl_min_fminimizer_type(_Struct):
    __slots__ = ('name', 'size', 'set_', 'iterate')
    def __init__(self, name=None, size=0, set_=None, iterate=None):
        self.name = name
        self.size = size
        self.set_ = set_
        self.iterate = iterate
    def copy(self):
        return gsl_min_fminimizer_type(self.name, self.size, self.set_, self.iterate)

class gsl_min_fminimizer(_Struct):
    __slots__ = ('type_', 'function', 'x_minimum', 'x_lower', 'x_upper', 'f_minimum', 'f_lower', 'f_upper', 'state')
    def __init__(self, type_=None, function=None, x_minimum=0.0, x_lower=0.0, x_upper=0.0, f_minimum=0.0, f_lower=0.0, f_upper=0.0, state=None):
        self.type_ = type_
        self.function = function
        self.x_minimum = x_minimum
        self.x_lower = x_lower
        self.x_upper = x_upper
        self.f_minimum = f_minimum
        self.f_lower = f_lower
        self.f_upper = f_upper
        self.state = state
    def copy(self):
        return gsl_min_fminimizer(self.type_, self.function, self.x_minimum, self.x_lower, self.x_upper, self.f_minimum, self.f_lower, self.f_upper, self.state)

class gsl_monte_function_struct(_Struct):
    __slots__ = ('f', 'dim', 'params')
    def __init__(self, f=None, dim=0, params=None):
        self.f = f
        self.dim = dim
        self.params = params
    def copy(self):
        return gsl_monte_function_struct(self.f, self.dim, self.params)

class gsl_monte_vegas_state(_Struct):
    __slots__ = ('dim', 'bins_max', 'bins', 'boxes', 'xi', 'xin', 'delx', 'weight', 'vol', 'x', 'bin', 'box', 'd', 'alpha', 'mode', 'verbose', 'iterations', 'stage', 'jac', 'wtd_int_sum', 'sum_wgts', 'chi_sum', 'chisq', 'result', 'sigma', 'it_start', 'it_num', 'samples', 'calls_per_box', 'ostream', 'fscale')
    def __init__(self, dim=0, bins_max=0, bins=0, boxes=0, xi=None, xin=None, delx=None, weight=None, vol=0.0, x=None, bin=None, box=None, d=None, alpha=0.0, mode=0, verbose=0, iterations=0, stage=0, jac=0.0, wtd_int_sum=0.0, sum_wgts=0.0, chi_sum=0.0, chisq=0.0, result=0.0, sigma=0.0, it_start=0, it_num=0, samples=0, calls_per_box=0, ostream=None, fscale=0.0):
        self.dim = dim
        self.bins_max = bins_max
        self.bins = bins
        self.boxes = boxes
        self.xi = xi
        self.xin = xin
        self.delx = delx
        self.weight = weight
        self.vol = vol
        self.x = x
        self.bin = bin
        self.box = box
        self.d = d
        self.alpha = alpha
        self.mode = mode
        self.verbose = verbose
        self.iterations = iterations
        self.stage = stage
        self.jac = jac
        self.wtd_int_sum = wtd_int_sum
        self.sum_wgts = sum_wgts
        self.chi_sum = chi_sum
        self.chisq = chisq
        self.result = result
        self.sigma = sigma
        self.it_start = it_start
        self.it_num = it_num
        self.samples = samples
        self.calls_per_box = calls_per_box
        self.ostream = ostream
        self.fscale = fscale
    def copy(self):
        return gsl_monte_vegas_state(self.dim, self.bins_max, self.bins, self.boxes, self.xi, self.xin, self.delx, self.weight, self.vol, self.x, self.bin, self.box, self.d, self.alpha, self.mode, self.verbose, self.iterations, self.stage, self.jac, self.wtd_int_sum, self.sum_wgts, self.chi_sum, self.chisq, self.result, self.sigma, self.it_start, self.it_num, self.samples, self.calls_per_box, self.ostream, self.fscale)

class gsl_monte_vegas_params(_Struct):
    __slots__ = ('alpha', 'iterations', 'stage', 'mode', 'verbose', 'ostream')
    def __init__(self, alpha=0.0, iterations=0, stage=0, mode=0, verbose=0, ostream=None):
        self.alpha = alpha
        self.iterations = iterations
        self.stage = stage
        self.mode = mode
        self.verbose = verbose
        self.ostream = ostream
    def copy(self):
        return gsl_monte_vegas_params(self.alpha, self.iterations, self.stage, self.mode, self.verbose, self.ostream)

class gsl_monte_plain_state(_Struct):
    __slots__ = ('dim', 'x')
    def __init__(self, dim=0, x=None):
        self.dim = dim
        self.x = x
    def copy(self):
        return gsl_monte_plain_state(self.dim, self.x)

class gsl_monte_miser_state(_Struct):
    __slots__ = ('min_calls', 'min_calls_per_bisection', 'dither', 'estimate_frac', 'alpha', 'dim', 'estimate_style', 'depth', 'verbose', 'x', 'xmid', 'sigma_l', 'sigma_r', 'fmax_l', 'fmax_r', 'fmin_l', 'fmin_r', 'fsum_l', 'fsum_r', 'fsum2_l', 'fsum2_r', 'hits_l', 'hits_r')
    def __init__(self, min_calls=0, min_calls_per_bisection=0, dither=0.0, estimate_frac=0.0, alpha=0.0, dim=0, estimate_style=0, depth=0, verbose=0, x=None, xmid=None, sigma_l=None, sigma_r=None, fmax_l=None, fmax_r=None, fmin_l=None, fmin_r=None, fsum_l=None, fsum_r=None, fsum2_l=None, fsum2_r=None, hits_l=None, hits_r=None):
        self.min_calls = min_calls
        self.min_calls_per_bisection = min_calls_per_bisection
        self.dither = dither
        self.estimate_frac = estimate_frac
        self.alpha = alpha
        self.dim = dim
        self.estimate_style = estimate_style
        self.depth = depth
        self.verbose = verbose
        self.x = x
        self.xmid = xmid
        self.sigma_l = sigma_l
        self.sigma_r = sigma_r
        self.fmax_l = fmax_l
        self.fmax_r = fmax_r
        self.fmin_l = fmin_l
        self.fmin_r = fmin_r
        self.fsum_l = fsum_l
        self.fsum_r = fsum_r
        self.fsum2_l = fsum2_l
        self.fsum2_r = fsum2_r
        self.hits_l = hits_l
        self.hits_r = hits_r
    def copy(self):
        return gsl_monte_miser_state(self.min_calls, self.min_calls_per_bisection, self.dither, self.estimate_frac, self.alpha, self.dim, self.estimate_style, self.depth, self.verbose, self.x, self.xmid, self.sigma_l, self.sigma_r, self.fmax_l, self.fmax_r, self.fmin_l, self.fmin_r, self.fsum_l, self.fsum_r, self.fsum2_l, self.fsum2_r, self.hits_l, self.hits_r)

class gsl_monte_miser_params(_Struct):
    __slots__ = ('estimate_frac', 'min_calls', 'min_calls_per_bisection', 'alpha', 'dither')
    def __init__(self, estimate_frac=0.0, min_calls=0, min_calls_per_bisection=0, alpha=0.0, dither=0.0):
        self.estimate_frac = estimate_frac
        self.min_calls = min_calls
        self.min_calls_per_bisection = min_calls_per_bisection
        self.alpha = alpha
        self.dither = dither
    def copy(self):
        return gsl_monte_miser_params(self.estimate_frac, self.min_calls, self.min_calls_per_bisection, self.alpha, self.dither)

class gsl_multifit_function_struct(_Struct):
    __slots__ = ('f', 'n', 'p', 'params')
    def __init__(self, f=None, n=0, p=0, params=None):
        self.f = f
        self.n = n
        self.p = p
        self.params = params
    def copy(self):
        return gsl_multifit_function_struct(self.f, self.n, self.p, self.params)

class gsl_multifit_fsolver_type(_Struct):
    __slots__ = ('name', 'size', 'alloc', 'set_', 'iterate', 'free')
    def __init__(self, name=None, size=0, alloc=None, set_=None, iterate=None, free=None):
        self.name = name
        self.size = size
        self.alloc = alloc
        self.set_ = set_
        self.iterate = iterate
        self.free = free
    def copy(self):
        return gsl_multifit_fsolver_type(self.name, self.size, self.alloc, self.set_, self.iterate, self.free)

class gsl_multifit_fsolver(_Struct):
    __slots__ = ('type_', 'function', 'x', 'f', 'dx', 'state')
    def __init__(self, type_=None, function=None, x=None, f=None, dx=None, state=None):
        self.type_ = type_
        self.function = function
        self.x = x
        self.f = f
        self.dx = dx
        self.state = state
    def copy(self):
        return gsl_multifit_fsolver(self.type_, self.function, self.x, self.f, self.dx, self.state)

class gsl_multifit_function_fdf_struct(_Struct):
    __slots__ = ('f', 'df', 'fdf', 'n', 'p', 'params', 'nevalf', 'nevaldf')
    def __init__(self, f=None, df=None, fdf=None, n=0, p=0, params=None, nevalf=0, nevaldf=0):
        self.f = f
        self.df = df
        self.fdf = fdf
        self.n = n
        self.p = p
        self.params = params
        self.nevalf = nevalf
        self.nevaldf = nevaldf
    def copy(self):
        return gsl_multifit_function_fdf_struct(self.f, self.df, self.fdf, self.n, self.p, self.params, self.nevalf, self.nevaldf)

class gsl_multifit_fdfsolver_type(_Struct):
    __slots__ = ('name', 'size', 'alloc', 'set_', 'iterate', 'gradient', 'jac', 'free')
    def __init__(self, name=None, size=0, alloc=None, set_=None, iterate=None, gradient=None, jac=None, free=None):
        self.name = name
        self.size = size
        self.alloc = alloc
        self.set_ = set_
        self.iterate = iterate
        self.gradient = gradient
        self.jac = jac
        self.free = free
    def copy(self):
        return gsl_multifit_fdfsolver_type(self.name, self.size, self.alloc, self.set_, self.iterate, self.gradient, self.jac, self.free)

class gsl_multifit_fdfsolver(_Struct):
    __slots__ = ('type_', 'fdf', 'x', 'f', 'dx', 'g', 'sqrt_wts', 'niter', 'state')
    def __init__(self, type_=None, fdf=None, x=None, f=None, dx=None, g=None, sqrt_wts=None, niter=0, state=None):
        self.type_ = type_
        self.fdf = fdf
        self.x = x
        self.f = f
        self.dx = dx
        self.g = g
        self.sqrt_wts = sqrt_wts
        self.niter = niter
        self.state = state
    def copy(self):
        return gsl_multifit_fdfsolver(self.type_, self.fdf, self.x, self.f, self.dx, self.g, self.sqrt_wts, self.niter, self.state)

class gsl_multifit_fdfridge(_Struct):
    __slots__ = ('n', 'p', 'lambda_', 'L_diag', 'L', 'f', 'wts', 's', 'fdf', 'fdftik')
    def __init__(self, n=0, p=0, lambda_=0.0, L_diag=None, L=None, f=None, wts=None, s=None, fdf=None, fdftik=None):
        self.n = n
        self.p = p
        self.lambda_ = lambda_
        self.L_diag = L_diag
        self.L = L
        self.f = f
        self.wts = wts
        self.s = s
        self.fdf = fdf
        self.fdftik = gsl_multifit_function_fdf_struct() if fdftik is None else fdftik
    def copy(self):
        return gsl_multifit_fdfridge(self.n, self.p, self.lambda_, self.L_diag, self.L, self.f, self.wts, self.s, self.fdf, self.fdftik.copy())

class gsl_multifit_linear_workspace(_Struct):
    __slots__ = ('nmax', 'pmax', 'n', 'p', 'A', 'Q', 'QSI', 'S', 't', 'xt', 'D', 'rcond')
    def __init__(self, nmax=0, pmax=0, n=0, p=0, A=None, Q=None, QSI=None, S=None, t=None, xt=None, D=None, rcond=0.0):
        self.nmax = nmax
        self.pmax = pmax
        self.n = n
        self.p = p
        self.A = A
        self.Q = Q
        self.QSI = QSI
        self.S = S
        self.t = t
        self.xt = xt
        self.D = D
        self.rcond = rcond
    def copy(self):
        return gsl_multifit_linear_workspace(self.nmax, self.pmax, self.n, self.p, self.A, self.Q, self.QSI, self.S, self.t, self.xt, self.D, self.rcond)

class gsl_multifit_robust_type(_Struct):
    __slots__ = ('name', 'wfun', 'psi_deriv', 'tuning_default')
    def __init__(self, name=None, wfun=None, psi_deriv=None, tuning_default=0.0):
        self.name = name
        self.wfun = wfun
        self.psi_deriv = psi_deriv
        self.tuning_default = tuning_default
    def copy(self):
        return gsl_multifit_robust_type(self.name, self.wfun, self.psi_deriv, self.tuning_default)

class gsl_multifit_robust_stats(_Struct):
    __slots__ = ('sigma_ols', 'sigma_mad', 'sigma_rob', 'sigma', 'Rsq', 'adj_Rsq', 'rmse', 'sse', 'dof', 'numit', 'weights', 'r')
    def __init__(self, sigma_ols=0.0, sigma_mad=0.0, sigma_rob=0.0, sigma=0.0, Rsq=0.0, adj_Rsq=0.0, rmse=0.0, sse=0.0, dof=0, numit=0, weights=None, r=None):
        self.sigma_ols = sigma_ols
        self.sigma_mad = sigma_mad
        self.sigma_rob = sigma_rob
        self.sigma = sigma
        self.Rsq = Rsq
        self.adj_Rsq = adj_Rsq
        self.rmse = rmse
        self.sse = sse
        self.dof = dof
        self.numit = numit
        self.weights = weights
        self.r = r
    def copy(self):
        return gsl_multifit_robust_stats(self.sigma_ols, self.sigma_mad, self.sigma_rob, self.sigma, self.Rsq, self.adj_Rsq, self.rmse, self.sse, self.dof, self.numit, self.weights, self.r)

class gsl_multifit_robust_workspace(_Struct):
    __slots__ = ('n', 'p', 'numit', 'maxiter', 'type_', 'tune', 'r', 'weights', 'c_prev', 'resfac', 'psi', 'dpsi', 'QSI', 'D', 'workn', 'stats', 'multifit_p')
    def __init__(self, n=0, p=0, numit=0, maxiter=0, type_=None, tune=0.0, r=None, weights=None, c_prev=None, resfac=None, psi=None, dpsi=None, QSI=None, D=None, workn=None, stats=None, multifit_p=None):
        self.n = n
        self.p = p
        self.numit = numit
        self.maxiter = maxiter
        self.type_ = type_
        self.tune = tune
        self.r = r
        self.weights = weights
        self.c_prev = c_prev
        self.resfac = resfac
        self.psi = psi
        self.dpsi = dpsi
        self.QSI = QSI
        self.D = D
        self.workn = workn
        self.stats = gsl_multifit_robust_stats() if stats is None else stats
        self.multifit_p = multifit_p
    def copy(self):
        return gsl_multifit_robust_workspace(self.n, self.p, self.numit, self.maxiter, self.type_, self.tune, self.r, self.weights, self.c_prev, self.resfac, self.psi, self.dpsi, self.QSI, self.D, self.workn, self.stats.copy(), self.multifit_p)

class gsl_multifit_nlinear_fdf(_Struct):
    __slots__ = ('f', 'df', 'fvv', 'n', 'p', 'params', 'nevalf', 'nevaldf', 'nevalfvv')
    def __init__(self, f=None, df=None, fvv=None, n=0, p=0, params=None, nevalf=0, nevaldf=0, nevalfvv=0):
        self.f = f
        self.df = df
        self.fvv = fvv
        self.n = n
        self.p = p
        self.params = params
        self.nevalf = nevalf
        self.nevaldf = nevaldf
        self.nevalfvv = nevalfvv
    def copy(self):
        return gsl_multifit_nlinear_fdf(self.f, self.df, self.fvv, self.n, self.p, self.params, self.nevalf, self.nevaldf, self.nevalfvv)

class gsl_multifit_nlinear_trs(_Struct):
    __slots__ = ('name', 'alloc', 'init', 'preloop', 'step', 'preduction', 'free')
    def __init__(self, name=None, alloc=None, init=None, preloop=None, step=None, preduction=None, free=None):
        self.name = name
        self.alloc = alloc
        self.init = init
        self.preloop = preloop
        self.step = step
        self.preduction = preduction
        self.free = free
    def copy(self):
        return gsl_multifit_nlinear_trs(self.name, self.alloc, self.init, self.preloop, self.step, self.preduction, self.free)

class gsl_multifit_nlinear_scale(_Struct):
    __slots__ = ('name', 'init', 'update')
    def __init__(self, name=None, init=None, update=None):
        self.name = name
        self.init = init
        self.update = update
    def copy(self):
        return gsl_multifit_nlinear_scale(self.name, self.init, self.update)

class gsl_multifit_nlinear_solver(_Struct):
    __slots__ = ('name', 'alloc', 'init', 'presolve', 'solve', 'rcond', 'free')
    def __init__(self, name=None, alloc=None, init=None, presolve=None, solve=None, rcond=None, free=None):
        self.name = name
        self.alloc = alloc
        self.init = init
        self.presolve = presolve
        self.solve = solve
        self.rcond = rcond
        self.free = free
    def copy(self):
        return gsl_multifit_nlinear_solver(self.name, self.alloc, self.init, self.presolve, self.solve, self.rcond, self.free)

class gsl_multifit_nlinear_parameters(_Struct):
    __slots__ = ('trs', 'scale', 'solver', 'fdtype', 'factor_up', 'factor_down', 'avmax', 'h_df', 'h_fvv')
    def __init__(self, trs=None, scale=None, solver=None, fdtype=0, factor_up=0.0, factor_down=0.0, avmax=0.0, h_df=0.0, h_fvv=0.0):
        self.trs = trs
        self.scale = scale
        self.solver = solver
        self.fdtype = fdtype
        self.factor_up = factor_up
        self.factor_down = factor_down
        self.avmax = avmax
        self.h_df = h_df
        self.h_fvv = h_fvv
    def copy(self):
        return gsl_multifit_nlinear_parameters(self.trs, self.scale, self.solver, self.fdtype, self.factor_up, self.factor_down, self.avmax, self.h_df, self.h_fvv)

class gsl_multifit_nlinear_type(_Struct):
    __slots__ = ('name', 'alloc', 'init', 'iterate', 'rcond', 'avratio', 'free')
    def __init__(self, name=None, alloc=None, init=None, iterate=None, rcond=None, avratio=None, free=None):
        self.name = name
        self.alloc = alloc
        self.init = init
        self.iterate = iterate
        self.rcond = rcond
        self.avratio = avratio
        self.free = free
    def copy(self):
        return gsl_multifit_nlinear_type(self.name, self.alloc, self.init, self.iterate, self.rcond, self.avratio, self.free)

class gsl_multifit_nlinear_trust_state(_Struct):
    __slots__ = ('x', 'f', 'g', 'J', 'diag', 'sqrt_wts', 'mu', 'params', 'solver_state', 'fdf', 'avratio')
    def __init__(self, x=None, f=None, g=None, J=None, diag=None, sqrt_wts=None, mu=None, params=None, solver_state=None, fdf=None, avratio=None):
        self.x = x
        self.f = f
        self.g = g
        self.J = J
        self.diag = diag
        self.sqrt_wts = sqrt_wts
        self.mu = mu
        self.params = params
        self.solver_state = solver_state
        self.fdf = fdf
        self.avratio = avratio
    def copy(self):
        return gsl_multifit_nlinear_trust_state(self.x, self.f, self.g, self.J, self.diag, self.sqrt_wts, self.mu, self.params, self.solver_state, self.fdf, self.avratio)

class gsl_multifit_nlinear_workspace(_Struct):
    __slots__ = ('type_', 'fdf', 'x', 'f', 'dx', 'g', 'J', 'sqrt_wts_work', 'sqrt_wts', 'niter', 'params', 'state')
    def __init__(self, type_=None, fdf=None, x=None, f=None, dx=None, g=None, J=None, sqrt_wts_work=None, sqrt_wts=None, niter=0, params=None, state=None):
        self.type_ = type_
        self.fdf = fdf
        self.x = x
        self.f = f
        self.dx = dx
        self.g = g
        self.J = J
        self.sqrt_wts_work = sqrt_wts_work
        self.sqrt_wts = sqrt_wts
        self.niter = niter
        self.params = gsl_multifit_nlinear_parameters() if params is None else params
        self.state = state
    def copy(self):
        return gsl_multifit_nlinear_workspace(self.type_, self.fdf, self.x, self.f, self.dx, self.g, self.J, self.sqrt_wts_work, self.sqrt_wts, self.niter, self.params.copy(), self.state)

class gsl_multilarge_linear_type(_Struct):
    __slots__ = ('name', 'alloc', 'reset', 'accumulate', 'solve', 'rcond', 'lcurve', 'matrix_ptr', 'rhs_ptr', 'free')
    def __init__(self, name=None, alloc=None, reset=None, accumulate=None, solve=None, rcond=None, lcurve=None, matrix_ptr=None, rhs_ptr=None, free=None):
        self.name = name
        self.alloc = alloc
        self.reset = reset
        self.accumulate = accumulate
        self.solve = solve
        self.rcond = rcond
        self.lcurve = lcurve
        self.matrix_ptr = matrix_ptr
        self.rhs_ptr = rhs_ptr
        self.free = free
    def copy(self):
        return gsl_multilarge_linear_type(self.name, self.alloc, self.reset, self.accumulate, self.solve, self.rcond, self.lcurve, self.matrix_ptr, self.rhs_ptr, self.free)

class gsl_multilarge_linear_workspace(_Struct):
    __slots__ = ('type_', 'state', 'p')
    def __init__(self, type_=None, state=None, p=0):
        self.type_ = type_
        self.state = state
        self.p = p
    def copy(self):
        return gsl_multilarge_linear_workspace(self.type_, self.state, self.p)

class gsl_multilarge_nlinear_fdf(_Struct):
    __slots__ = ('f', 'df', 'fvv', 'n', 'p', 'params', 'nevalf', 'nevaldfu', 'nevaldf2', 'nevalfvv')
    def __init__(self, f=None, df=None, fvv=None, n=0, p=0, params=None, nevalf=0, nevaldfu=0, nevaldf2=0, nevalfvv=0):
        self.f = f
        self.df = df
        self.fvv = fvv
        self.n = n
        self.p = p
        self.params = params
        self.nevalf = nevalf
        self.nevaldfu = nevaldfu
        self.nevaldf2 = nevaldf2
        self.nevalfvv = nevalfvv
    def copy(self):
        return gsl_multilarge_nlinear_fdf(self.f, self.df, self.fvv, self.n, self.p, self.params, self.nevalf, self.nevaldfu, self.nevaldf2, self.nevalfvv)

class gsl_multilarge_nlinear_trs(_Struct):
    __slots__ = ('name', 'alloc', 'init', 'preloop', 'step', 'preduction', 'free')
    def __init__(self, name=None, alloc=None, init=None, preloop=None, step=None, preduction=None, free=None):
        self.name = name
        self.alloc = alloc
        self.init = init
        self.preloop = preloop
        self.step = step
        self.preduction = preduction
        self.free = free
    def copy(self):
        return gsl_multilarge_nlinear_trs(self.name, self.alloc, self.init, self.preloop, self.step, self.preduction, self.free)

class gsl_multilarge_nlinear_scale(_Struct):
    __slots__ = ('name', 'init', 'update')
    def __init__(self, name=None, init=None, update=None):
        self.name = name
        self.init = init
        self.update = update
    def copy(self):
        return gsl_multilarge_nlinear_scale(self.name, self.init, self.update)

class gsl_multilarge_nlinear_solver(_Struct):
    __slots__ = ('name', 'alloc', 'init', 'presolve', 'solve', 'rcond', 'covar', 'free')
    def __init__(self, name=None, alloc=None, init=None, presolve=None, solve=None, rcond=None, covar=None, free=None):
        self.name = name
        self.alloc = alloc
        self.init = init
        self.presolve = presolve
        self.solve = solve
        self.rcond = rcond
        self.covar = covar
        self.free = free
    def copy(self):
        return gsl_multilarge_nlinear_solver(self.name, self.alloc, self.init, self.presolve, self.solve, self.rcond, self.covar, self.free)

class gsl_multilarge_nlinear_parameters(_Struct):
    __slots__ = ('trs', 'scale', 'solver', 'fdtype', 'factor_up', 'factor_down', 'avmax', 'h_df', 'h_fvv', 'max_iter', 'tol')
    def __init__(self, trs=None, scale=None, solver=None, fdtype=0, factor_up=0.0, factor_down=0.0, avmax=0.0, h_df=0.0, h_fvv=0.0, max_iter=0, tol=0.0):
        self.trs = trs
        self.scale = scale
        self.solver = solver
        self.fdtype = fdtype
        self.factor_up = factor_up
        self.factor_down = factor_down
        self.avmax = avmax
        self.h_df = h_df
        self.h_fvv = h_fvv
        self.max_iter = max_iter
        self.tol = tol
    def copy(self):
        return gsl_multilarge_nlinear_parameters(self.trs, self.scale, self.solver, self.fdtype, self.factor_up, self.factor_down, self.avmax, self.h_df, self.h_fvv, self.max_iter, self.tol)

class gsl_multilarge_nlinear_type(_Struct):
    __slots__ = ('name', 'alloc', 'init', 'iterate', 'rcond', 'covar', 'avratio', 'free')
    def __init__(self, name=None, alloc=None, init=None, iterate=None, rcond=None, covar=None, avratio=None, free=None):
        self.name = name
        self.alloc = alloc
        self.init = init
        self.iterate = iterate
        self.rcond = rcond
        self.covar = covar
        self.avratio = avratio
        self.free = free
    def copy(self):
        return gsl_multilarge_nlinear_type(self.name, self.alloc, self.init, self.iterate, self.rcond, self.covar, self.avratio, self.free)

class gsl_multilarge_nlinear_trust_state(_Struct):
    __slots__ = ('x', 'f', 'g', 'JTJ', 'diag', 'sqrt_wts', 'mu', 'params', 'solver_state', 'fdf', 'avratio')
    def __init__(self, x=None, f=None, g=None, JTJ=None, diag=None, sqrt_wts=None, mu=None, params=None, solver_state=None, fdf=None, avratio=None):
        self.x = x
        self.f = f
        self.g = g
        self.JTJ = JTJ
        self.diag = diag
        self.sqrt_wts = sqrt_wts
        self.mu = mu
        self.params = params
        self.solver_state = solver_state
        self.fdf = fdf
        self.avratio = avratio
    def copy(self):
        return gsl_multilarge_nlinear_trust_state(self.x, self.f, self.g, self.JTJ, self.diag, self.sqrt_wts, self.mu, self.params, self.solver_state, self.fdf, self.avratio)

class gsl_multilarge_nlinear_workspace(_Struct):
    __slots__ = ('type_', 'fdf', 'x', 'f', 'dx', 'g', 'JTJ', 'sqrt_wts_work', 'sqrt_wts', 'n', 'p', 'niter', 'params', 'state')
    def __init__(self, type_=None, fdf=None, x=None, f=None, dx=None, g=None, JTJ=None, sqrt_wts_work=None, sqrt_wts=None, n=0, p=0, niter=0, params=None, state=None):
        self.type_ = type_
        self.fdf = fdf
        self.x = x
        self.f = f
        self.dx = dx
        self.g = g
        self.JTJ = JTJ
        self.sqrt_wts_work = sqrt_wts_work
        self.sqrt_wts = sqrt_wts
        self.n = n
        self.p = p
        self.niter = niter
        self.params = gsl_multilarge_nlinear_parameters() if params is None else params
        self.state = state
    def copy(self):
        return gsl_multilarge_nlinear_workspace(self.type_, self.fdf, self.x, self.f, self.dx, self.g, self.JTJ, self.sqrt_wts_work, self.sqrt_wts, self.n, self.p, self.niter, self.params.copy(), self.state)

class gsl_multimin_function_struct(_Struct):
    __slots__ = ('f', 'n', 'params')
    def __init__(self, f=None, n=0, params=None):
        self.f = f
        self.n = n
        self.params = params
    def copy(self):
        return gsl_multimin_function_struct(self.f, self.n, self.params)

class gsl_multimin_function_fdf_struct(_Struct):
    __slots__ = ('f', 'df', 'fdf', 'n', 'params')
    def __init__(self, f=None, df=None, fdf=None, n=0, params=None):
        self.f = f
        self.df = df
        self.fdf = fdf
        self.n = n
        self.params = params
    def copy(self):
        return gsl_multimin_function_fdf_struct(self.f, self.df, self.fdf, self.n, self.params)

class gsl_multimin_fminimizer_type(_Struct):
    __slots__ = ('name', 'size', 'alloc', 'set_', 'iterate', 'free')
    def __init__(self, name=None, size=0, alloc=None, set_=None, iterate=None, free=None):
        self.name = name
        self.size = size
        self.alloc = alloc
        self.set_ = set_
        self.iterate = iterate
        self.free = free
    def copy(self):
        return gsl_multimin_fminimizer_type(self.name, self.size, self.alloc, self.set_, self.iterate, self.free)

class gsl_multimin_fminimizer(_Struct):
    __slots__ = ('type_', 'f', 'fval', 'x', 'size', 'state')
    def __init__(self, type_=None, f=None, fval=0.0, x=None, size=0.0, state=None):
        self.type_ = type_
        self.f = f
        self.fval = fval
        self.x = x
        self.size = size
        self.state = state
    def copy(self):
        return gsl_multimin_fminimizer(self.type_, self.f, self.fval, self.x, self.size, self.state)

class gsl_multimin_fdfminimizer_type(_Struct):
    __slots__ = ('name', 'size', 'alloc', 'set_', 'iterate', 'restart', 'free')
    def __init__(self, name=None, size=0, alloc=None, set_=None, iterate=None, restart=None, free=None):
        self.name = name
        self.size = size
        self.alloc = alloc
        self.set_ = set_
        self.iterate = iterate
        self.restart = restart
        self.free = free
    def copy(self):
        return gsl_multimin_fdfminimizer_type(self.name, self.size, self.alloc, self.set_, self.iterate, self.restart, self.free)

class gsl_multimin_fdfminimizer(_Struct):
    __slots__ = ('type_', 'fdf', 'f', 'x', 'gradient', 'dx', 'state')
    def __init__(self, type_=None, fdf=None, f=0.0, x=None, gradient=None, dx=None, state=None):
        self.type_ = type_
        self.fdf = fdf
        self.f = f
        self.x = x
        self.gradient = gradient
        self.dx = dx
        self.state = state
    def copy(self):
        return gsl_multimin_fdfminimizer(self.type_, self.fdf, self.f, self.x, self.gradient, self.dx, self.state)

class gsl_multiroot_function_struct(_Struct):
    __slots__ = ('f', 'n', 'params')
    def __init__(self, f=None, n=0, params=None):
        self.f = f
        self.n = n
        self.params = params
    def copy(self):
        return gsl_multiroot_function_struct(self.f, self.n, self.params)

class gsl_multiroot_fsolver_type(_Struct):
    __slots__ = ('name', 'size', 'alloc', 'set_', 'iterate', 'free')
    def __init__(self, name=None, size=0, alloc=None, set_=None, iterate=None, free=None):
        self.name = name
        self.size = size
        self.alloc = alloc
        self.set_ = set_
        self.iterate = iterate
        self.free = free
    def copy(self):
        return gsl_multiroot_fsolver_type(self.name, self.size, self.alloc, self.set_, self.iterate, self.free)

class gsl_multiroot_fsolver(_Struct):
    __slots__ = ('type_', 'function', 'x', 'f', 'dx', 'state')
    def __init__(self, type_=None, function=None, x=None, f=None, dx=None, state=None):
        self.type_ = type_
        self.function = function
        self.x = x
        self.f = f
        self.dx = dx
        self.state = state
    def copy(self):
        return gsl_multiroot_fsolver(self.type_, self.function, self.x, self.f, self.dx, self.state)

class gsl_multiroot_function_fdf_struct(_Struct):
    __slots__ = ('f', 'df', 'fdf', 'n', 'params')
    def __init__(self, f=None, df=None, fdf=None, n=0, params=None):
        self.f = f
        self.df = df
        self.fdf = fdf
        self.n = n
        self.params = params
    def copy(self):
        return gsl_multiroot_function_fdf_struct(self.f, self.df, self.fdf, self.n, self.params)

class gsl_multiroot_fdfsolver_type(_Struct):
    __slots__ = ('name', 'size', 'alloc', 'set_', 'iterate', 'free')
    def __init__(self, name=None, size=0, alloc=None, set_=None, iterate=None, free=None):
        self.name = name
        self.size = size
        self.alloc = alloc
        self.set_ = set_
        self.iterate = iterate
        self.free = free
    def copy(self):
        return gsl_multiroot_fdfsolver_type(self.name, self.size, self.alloc, self.set_, self.iterate, self.free)

class gsl_multiroot_fdfsolver(_Struct):
    __slots__ = ('type_', 'fdf', 'x', 'f', 'J', 'dx', 'state')
    def __init__(self, type_=None, fdf=None, x=None, f=None, J=None, dx=None, state=None):
        self.type_ = type_
        self.fdf = fdf
        self.x = x
        self.f = f
        self.J = J
        self.dx = dx
        self.state = state
    def copy(self):
        return gsl_multiroot_fdfsolver(self.type_, self.fdf, self.x, self.f, self.J, self.dx, self.state)

class gsl_multiset_struct(_Struct):
    __slots__ = ('n', 'k', 'data')
    def __init__(self, n=0, k=0, data=None):
        self.n = n
        self.k = k
        self.data = data
    def copy(self):
        return gsl_multiset_struct(self.n, self.k, self.data)

class gsl_odeiv_system(_Struct):
    __slots__ = ('function', 'jacobian', 'dimension', 'params')
    def __init__(self, function=None, jacobian=None, dimension=0, params=None):
        self.function = function
        self.jacobian = jacobian
        self.dimension = dimension
        self.params = params
    def copy(self):
        return gsl_odeiv_system(self.function, self.jacobian, self.dimension, self.params)

class gsl_odeiv_step_type(_Struct):
    __slots__ = ('name', 'can_use_dydt_in', 'gives_exact_dydt_out', 'alloc', 'apply', 'reset', 'order', 'free')
    def __init__(self, name=None, can_use_dydt_in=0, gives_exact_dydt_out=0, alloc=None, apply=None, reset=None, order=None, free=None):
        self.name = name
        self.can_use_dydt_in = can_use_dydt_in
        self.gives_exact_dydt_out = gives_exact_dydt_out
        self.alloc = alloc
        self.apply = apply
        self.reset = reset
        self.order = order
        self.free = free
    def copy(self):
        return gsl_odeiv_step_type(self.name, self.can_use_dydt_in, self.gives_exact_dydt_out, self.alloc, self.apply, self.reset, self.order, self.free)

class gsl_odeiv_step(_Struct):
    __slots__ = ('type_', 'dimension', 'state')
    def __init__(self, type_=None, dimension=0, state=None):
        self.type_ = type_
        self.dimension = dimension
        self.state = state
    def copy(self):
        return gsl_odeiv_step(self.type_, self.dimension, self.state)

class gsl_odeiv_control_type(_Struct):
    __slots__ = ('name', 'alloc', 'init', 'hadjust', 'free')
    def __init__(self, name=None, alloc=None, init=None, hadjust=None, free=None):
        self.name = name
        self.alloc = alloc
        self.init = init
        self.hadjust = hadjust
        self.free = free
    def copy(self):
        return gsl_odeiv_control_type(self.name, self.alloc, self.init, self.hadjust, self.free)

class gsl_odeiv_control(_Struct):
    __slots__ = ('type_', 'state')
    def __init__(self, type_=None, state=None):
        self.type_ = type_
        self.state = state
    def copy(self):
        return gsl_odeiv_control(self.type_, self.state)

class gsl_odeiv_evolve(_Struct):
    __slots__ = ('dimension', 'y0', 'yerr', 'dydt_in', 'dydt_out', 'last_step', 'count', 'failed_steps')
    def __init__(self, dimension=0, y0=None, yerr=None, dydt_in=None, dydt_out=None, last_step=0.0, count=0, failed_steps=0):
        self.dimension = dimension
        self.y0 = y0
        self.yerr = yerr
        self.dydt_in = dydt_in
        self.dydt_out = dydt_out
        self.last_step = last_step
        self.count = count
        self.failed_steps = failed_steps
    def copy(self):
        return gsl_odeiv_evolve(self.dimension, self.y0, self.yerr, self.dydt_in, self.dydt_out, self.last_step, self.count, self.failed_steps)

class gsl_odeiv2_system(_Struct):
    __slots__ = ('function', 'jacobian', 'dimension', 'params')
    def __init__(self, function=None, jacobian=None, dimension=0, params=None):
        self.function = function
        self.jacobian = jacobian
        self.dimension = dimension
        self.params = params
    def copy(self):
        return gsl_odeiv2_system(self.function, self.jacobian, self.dimension, self.params)

class gsl_odeiv2_step_type(_Struct):
    __slots__ = ('name', 'can_use_dydt_in', 'gives_exact_dydt_out', 'alloc', 'apply', 'set_driver', 'reset', 'order', 'free')
    def __init__(self, name=None, can_use_dydt_in=0, gives_exact_dydt_out=0, alloc=None, apply=None, set_driver=None, reset=None, order=None, free=None):
        self.name = name
        self.can_use_dydt_in = can_use_dydt_in
        self.gives_exact_dydt_out = gives_exact_dydt_out
        self.alloc = alloc
        self.apply = apply
        self.set_driver = set_driver
        self.reset = reset
        self.order = order
        self.free = free
    def copy(self):
        return gsl_odeiv2_step_type(self.name, self.can_use_dydt_in, self.gives_exact_dydt_out, self.alloc, self.apply, self.set_driver, self.reset, self.order, self.free)

class gsl_odeiv2_step_struct(_Struct):
    __slots__ = ('type_', 'dimension', 'state')
    def __init__(self, type_=None, dimension=0, state=None):
        self.type_ = type_
        self.dimension = dimension
        self.state = state
    def copy(self):
        return gsl_odeiv2_step_struct(self.type_, self.dimension, self.state)

class gsl_odeiv2_control_type(_Struct):
    __slots__ = ('name', 'alloc', 'init', 'hadjust', 'errlevel', 'set_driver', 'free')
    def __init__(self, name=None, alloc=None, init=None, hadjust=None, errlevel=None, set_driver=None, free=None):
        self.name = name
        self.alloc = alloc
        self.init = init
        self.hadjust = hadjust
        self.errlevel = errlevel
        self.set_driver = set_driver
        self.free = free
    def copy(self):
        return gsl_odeiv2_control_type(self.name, self.alloc, self.init, self.hadjust, self.errlevel, self.set_driver, self.free)

class gsl_odeiv2_control_struct(_Struct):
    __slots__ = ('type_', 'state')
    def __init__(self, type_=None, state=None):
        self.type_ = type_
        self.state = state
    def copy(self):
        return gsl_odeiv2_control_struct(self.type_, self.state)

class gsl_odeiv2_evolve_struct(_Struct):
    __slots__ = ('dimension', 'y0', 'yerr', 'dydt_in', 'dydt_out', 'last_step', 'count', 'failed_steps', 'driver')
    def __init__(self, dimension=0, y0=None, yerr=None, dydt_in=None, dydt_out=None, last_step=0.0, count=0, failed_steps=0, driver=None):
        self.dimension = dimension
        self.y0 = y0
        self.yerr = yerr
        self.dydt_in = dydt_in
        self.dydt_out = dydt_out
        self.last_step = last_step
        self.count = count
        self.failed_steps = failed_steps
        self.driver = driver
    def copy(self):
        return gsl_odeiv2_evolve_struct(self.dimension, self.y0, self.yerr, self.dydt_in, self.dydt_out, self.last_step, self.count, self.failed_steps, self.driver)

class gsl_odeiv2_driver_struct(_Struct):
    __slots__ = ('sys', 's', 'c', 'e', 'h', 'hmin', 'hmax', 'n', 'nmax')
    def __init__(self, sys=None, s=None, c=None, e=None, h=0.0, hmin=0.0, hmax=0.0, n=0, nmax=0):
        self.sys = sys
        self.s = s
        self.c = c
        self.e = e
        self.h = h
        self.hmin = hmin
        self.hmax = hmax
        self.n = n
        self.nmax = nmax
    def copy(self):
        return gsl_odeiv2_driver_struct(self.sys, self.s, self.c, self.e, self.h, self.hmin, self.hmax, self.n, self.nmax)

class gsl_qrng_type(_Struct):
    __slots__ = ('name', 'max_dimension', 'state_size', 'init_state', 'get')
    def __init__(self, name=None, max_dimension=0, state_size=None, init_state=None, get=None):
        self.name = name
        self.max_dimension = max_dimension
        self.state_size = state_size
        self.init_state = init_state
        self.get = get
    def copy(self):
        return gsl_qrng_type(self.name, self.max_dimension, self.state_size, self.init_state, self.get)

class gsl_qrng(_Struct):
    __slots__ = ('type_', 'dimension', 'state_size', 'state')
    def __init__(self, type_=None, dimension=0, state_size=0, state=None):
        self.type_ = type_
        self.dimension = dimension
        self.state_size = state_size
        self.state = state
    def copy(self):
        return gsl_qrng(self.type_, self.dimension, self.state_size, self.state)

class gsl_root_fsolver_type(_Struct):
    __slots__ = ('name', 'size', 'set_', 'iterate')
    def __init__(self, name=None, size=0, set_=None, iterate=None):
        self.name = name
        self.size = size
        self.set_ = set_
        self.iterate = iterate
    def copy(self):
        return gsl_root_fsolver_type(self.name, self.size, self.set_, self.iterate)

class gsl_root_fsolver(_Struct):
    __slots__ = ('type_', 'function', 'root', 'x_lower', 'x_upper', 'state')
    def __init__(self, type_=None, function=None, root=0.0, x_lower=0.0, x_upper=0.0, state=None):
        self.type_ = type_
        self.function = function
        self.root = root
        self.x_lower = x_lower
        self.x_upper = x_upper
        self.state = state
    def copy(self):
        return gsl_root_fsolver(self.type_, self.function, self.root, self.x_lower, self.x_upper, self.state)

class gsl_root_fdfsolver_type(_Struct):
    __slots__ = ('name', 'size', 'set_', 'iterate')
    def __init__(self, name=None, size=0, set_=None, iterate=None):
        self.name = name
        self.size = size
        self.set_ = set_
        self.iterate = iterate
    def copy(self):
        return gsl_root_fdfsolver_type(self.name, self.size, self.set_, self.iterate)

class gsl_root_fdfsolver(_Struct):
    __slots__ = ('type_', 'fdf', 'root', 'state')
    def __init__(self, type_=None, fdf=None, root=0.0, state=None):
        self.type_ = type_
        self.fdf = fdf
        self.root = root
        self.state = state
    def copy(self):
        return gsl_root_fdfsolver(self.type_, self.fdf, self.root, self.state)

class gsl_wrstat_workspace(_Struct):
    __slots__ = ('W', 'W2', 'min_', 'max_', 'wmean', 'M2', 'M3', 'M4', 'n', 'k', 'nmax', 'cap', 'lev', 'nlevels', 'budget', 'buf_x', 'buf_w', 'rng')
    def __init__(self, W=0.0, W2=0.0, min_=0.0, max_=0.0, wmean=0.0, M2=0.0, M3=0.0, M4=0.0, n=0, k=0, nmax=0, cap=None, lev=None, nlevels=0, budget=0, buf_x=None, buf_w=None, rng=0):
        self.W = W
        self.W2 = W2
        self.min_ = min_
        self.max_ = max_
        self.wmean = wmean
        self.M2 = M2
        self.M3 = M3
        self.M4 = M4
        self.n = n
        self.k = k
        self.nmax = nmax
        self.cap = cap
        self.lev = lev
        self.nlevels = nlevels
        self.budget = budget
        self.buf_x = buf_x
        self.buf_w = buf_w
        self.rng = rng
    def copy(self):
        return gsl_wrstat_workspace(self.W, self.W2, self.min_, self.max_, self.wmean, self.M2, self.M3, self.M4, self.n, self.k, self.nmax, self.cap, self.lev, self.nlevels, self.budget, self.buf_x, self.buf_w, self.rng)

class gsl_rstat_quantile_workspace(_Struct):
    __slots__ = ('p', 'q', 'npos', 'np', 'dnp', 'n')
    def __init__(self, p=0.0, q=None, npos=None, np=None, dnp=None, n=0):
        self.p = p
        self.q = [0.0]*5 if q is None else q
        self.npos = [0]*5 if npos is None else npos
        self.np = [0.0]*5 if np is None else np
        self.dnp = [0.0]*5 if dnp is None else dnp
        self.n = n
    def copy(self):
        return gsl_rstat_quantile_workspace(self.p, list(self.q), list(self.npos), list(self.np), list(self.dnp), self.n)

class gsl_rstat_workspace(_Struct):
    __slots__ = ('min_', 'max_', 'mean', 'M2', 'M3', 'M4', 'n', 'k', 'nmax', 'cap', 'lev', 'nlevels', 'budget', 'buf', 'rng')
    def __init__(self, min_=0.0, max_=0.0, mean=0.0, M2=0.0, M3=0.0, M4=0.0, n=0, k=0, nmax=0, cap=None, lev=None, nlevels=0, budget=0, buf=None, rng=0):
        self.min_ = min_
        self.max_ = max_
        self.mean = mean
        self.M2 = M2
        self.M3 = M3
        self.M4 = M4
        self.n = n
        self.k = k
        self.nmax = nmax
        self.cap = cap
        self.lev = lev
        self.nlevels = nlevels
        self.budget = budget
        self.buf = buf
        self.rng = rng
    def copy(self):
        return gsl_rstat_workspace(self.min_, self.max_, self.mean, self.M2, self.M3, self.M4, self.n, self.k, self.nmax, self.cap, self.lev, self.nlevels, self.budget, self.buf, self.rng)

class gsl_siman_params_t(_Struct):
    __slots__ = ('n_tries', 'iters_fixed_T', 'step_size', 'k', 't_initial', 'mu_t', 't_min')
    def __init__(self, n_tries=0, iters_fixed_T=0, step_size=0.0, k=0.0, t_initial=0.0, mu_t=0.0, t_min=0.0):
        self.n_tries = n_tries
        self.iters_fixed_T = iters_fixed_T
        self.step_size = step_size
        self.k = k
        self.t_initial = t_initial
        self.mu_t = mu_t
        self.t_min = t_min
    def copy(self):
        return gsl_siman_params_t(self.n_tries, self.iters_fixed_T, self.step_size, self.k, self.t_initial, self.mu_t, self.t_min)

class gsl_ieee_float_rep(_Struct):
    __slots__ = ('sign', 'mantissa', 'exponent', 'type_')
    def __init__(self, sign=0, mantissa=None, exponent=0, type_=0):
        self.sign = sign
        self.mantissa = [0]*24 if mantissa is None else mantissa
        self.exponent = exponent
        self.type_ = type_
    def copy(self):
        return gsl_ieee_float_rep(self.sign, list(self.mantissa), self.exponent, self.type_)

class gsl_ieee_double_rep(_Struct):
    __slots__ = ('sign', 'mantissa', 'exponent', 'type_')
    def __init__(self, sign=0, mantissa=None, exponent=0, type_=0):
        self.sign = sign
        self.mantissa = [0]*53 if mantissa is None else mantissa
        self.exponent = exponent
        self.type_ = type_
    def copy(self):
        return gsl_ieee_double_rep(self.sign, list(self.mantissa), self.exponent, self.type_)

class gsl_spmatrix_pool_node(_Struct):
    __slots__ = ('next', 'block_ptr', 'free_slot')
    def __init__(self, next=None, block_ptr=None, free_slot=None):
        self.next = next
        self.block_ptr = block_ptr
        self.free_slot = free_slot
    def copy(self):
        return gsl_spmatrix_pool_node(self.next, self.block_ptr, self.free_slot)

class _anon1(_Struct):
    __slots__ = ('avl_table', 'rb_table')
    def __init__(self, avl_table=None, rb_table=None):
        self.avl_table = gsl_bst_avl_table() if avl_table is None else avl_table
        self.rb_table = gsl_bst_rb_table() if rb_table is None else rb_table
    def copy(self):
        return _anon1(self.avl_table.copy(), self.rb_table.copy())

class _anon2(_Struct):
    __slots__ = ('avl_trav', 'rb_trav')
    def __init__(self, avl_trav=None, rb_trav=None):
        self.avl_trav = gsl_bst_avl_traverser() if avl_trav is None else avl_trav
        self.rb_trav = gsl_bst_rb_traverser() if rb_trav is None else rb_trav
    def copy(self):
        return _anon2(self.avl_trav.copy(), self.rb_trav.copy())

class _anon3(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon3(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_complex_long_double(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon3() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_complex_long_double(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon4(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon4(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_complex(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon4() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_complex(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon5(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon5(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_complex_float(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon5() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_complex_float(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon6(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon6(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_long_double(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon6() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_long_double(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon7(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon7(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon7() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon8(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon8(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_float(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon8() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_float(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon9(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon9(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_ulong(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon9() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_ulong(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon10(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon10(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_long(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon10() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_long(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon11(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon11(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_uint(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon11() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_uint(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon12(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon12(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_int(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon12() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_int(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon13(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon13(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_ushort(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon13() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_ushort(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon14(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon14(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_short(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon14() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_short(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon15(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon15(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_uchar(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon15() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_uchar(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class _anon16(_Struct):
    __slots__ = ('work_void', 'work_int', 'work_atomic')
    def __init__(self, work_void=None, work_int=None, work_atomic=None):
        self.work_void = work_void
        self.work_int = work_int
        self.work_atomic = work_atomic
    def copy(self):
        return _anon16(self.work_void, self.work_int, self.work_atomic)

class gsl_spmatrix_char(_Struct):
    __slots__ = ('size1', 'size2', 'i', 'data', 'p', 'nzmax', 'nz', 'tree', 'pool', 'node_size', 'work', 'sptype', 'spflags')
    def __init__(self, size1=0, size2=0, i=None, data=None, p=None, nzmax=0, nz=0, tree=None, pool=None, node_size=0, work=None, sptype=0, spflags=0):
        self.size1 = size1
        self.size2 = size2
        self.i = i
        self.data = data
        self.p = p
        self.nzmax = nzmax
        self.nz = nz
        self.tree = tree
        self.pool = pool
        self.node_size = node_size
        self.work = _anon16() if work is None else work
        self.sptype = sptype
        self.spflags = spflags
    def copy(self):
        return gsl_spmatrix_char(self.size1, self.size2, self.i, self.data, self.p, self.nzmax, self.nz, self.tree, self.pool, self.node_size, self.work.copy(), self.sptype, self.spflags)

class gsl_sf_mathieu_workspace(_Struct):
    __slots__ = ('size', 'even_order', 'odd_order', 'extra_values', 'qa', 'qb', 'aa', 'bb', 'dd', 'ee', 'tt', 'e2', 'zz', 'eval', 'evec', 'wmat')
    def __init__(self, size=0, even_order=0, odd_order=0, extra_values=0, qa=0.0, qb=0.0, aa=None, bb=None, dd=None, ee=None, tt=None, e2=None, zz=None, eval=None, evec=None, wmat=None):
        self.size = size
        self.even_order = even_order
        self.odd_order = odd_order
        self.extra_values = extra_values
        self.qa = qa
        self.qb = qb
        self.aa = aa
        self.bb = bb
        self.dd = dd
        self.ee = ee
        self.tt = tt
        self.e2 = e2
        self.zz = zz
        self.eval = eval
        self.evec = evec
        self.wmat = wmat
    def copy(self):
        return gsl_sf_mathieu_workspace(self.size, self.even_order, self.odd_order, self.extra_values, self.qa, self.qb, self.aa, self.bb, self.dd, self.ee, self.tt, self.e2, self.zz, self.eval, self.evec, self.wmat)

class gsl_splinalg_itersolve_type(_Struct):
    __slots__ = ('name', 'alloc', 'iterate', 'normr', 'free')
    def __init__(self, name=None, alloc=None, iterate=None, normr=None, free=None):
        self.name = name
        self.alloc = alloc
        self.iterate = iterate
        self.normr = normr
        self.free = free
    def copy(self):
        return gsl_splinalg_itersolve_type(self.name, self.alloc, self.iterate, self.normr, self.free)

class gsl_splinalg_itersolve(_Struct):
    __slots__ = ('type_', 'normr', 'state')
    def __init__(self, type_=None, normr=0.0, state=None):
        self.type_ = type_
        self.normr = normr
        self.state = state
    def copy(self):
        return gsl_splinalg_itersolve(self.type_, self.normr, self.state)

class gsl_sum_levin_u_workspace(_Struct):
    __slots__ = ('size', 'i', 'terms_used', 'sum_plain', 'q_num', 'q_den', 'dq_num', 'dq_den', 'dsum')
    def __init__(self, size=0, i=0, terms_used=0, sum_plain=0.0, q_num=None, q_den=None, dq_num=None, dq_den=None, dsum=None):
        self.size = size
        self.i = i
        self.terms_used = terms_used
        self.sum_plain = sum_plain
        self.q_num = q_num
        self.q_den = q_den
        self.dq_num = dq_num
        self.dq_den = dq_den
        self.dsum = dsum
    def copy(self):
        return gsl_sum_levin_u_workspace(self.size, self.i, self.terms_used, self.sum_plain, self.q_num, self.q_den, self.dq_num, self.dq_den, self.dsum)

class gsl_sum_levin_utrunc_workspace(_Struct):
    __slots__ = ('size', 'i', 'terms_used', 'sum_plain', 'q_num', 'q_den', 'dsum')
    def __init__(self, size=0, i=0, terms_used=0, sum_plain=0.0, q_num=None, q_den=None, dsum=None):
        self.size = size
        self.i = i
        self.terms_used = terms_used
        self.sum_plain = sum_plain
        self.q_num = q_num
        self.q_den = q_den
        self.dsum = dsum
    def copy(self):
        return gsl_sum_levin_utrunc_workspace(self.size, self.i, self.terms_used, self.sum_plain, self.q_num, self.q_den, self.dsum)

class gsl_wavelet_type(_Struct):
    __slots__ = ('name', 'init')
    def __init__(self, name=None, init=None):
        self.name = name
        self.init = init
    def copy(self):
        return gsl_wavelet_type(self.name, self.init)

class gsl_wavelet(_Struct):
    __slots__ = ('type_', 'h1', 'g1', 'h2', 'g2', 'nc', 'offset')
    def __init__(self, type_=None, h1=None, g1=None, h2=None, g2=None, nc=0, offset=0):
        self.type_ = type_
        self.h1 = h1
        self.g1 = g1
        self.h2 = h2
        self.g2 = g2
        self.nc = nc
        self.offset = offset
    def copy(self):
        return gsl_wavelet(self.type_, self.h1, self.g1, self.h2, self.g2, self.nc, self.offset)

class gsl_wavelet_workspace(_Struct):
    __slots__ = ('scratch', 'n')
    def __init__(self, scratch=None, n=0):
        self.scratch = scratch
        self.n = n
    def copy(self):
        return gsl_wavelet_workspace(self.scratch, self.n)
