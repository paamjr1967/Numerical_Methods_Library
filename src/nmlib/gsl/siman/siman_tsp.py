"""Translated from siman/siman_tsp.c of the GNU Scientific Library 2.9.
Copyright (C) 1996, 1997, 1998, 1999, 2000 Mark Galassi
GNU General Public License, version 3 or later.
"""
from .._rt import _N, _Struct, _acos, _cos, _cpy, _fflush, _i32, _pn, _printf, _sarr, _sin
from .._types import gsl_siman_params_t

class s_tsp_city(_Struct):
    __slots__ = ('name', 'lat', 'longitude')

    def __init__(self, name=None, lat=0.0, longitude=0.0):
        self.name = name
        self.lat = lat
        self.longitude = longitude

    def copy(self):
        return s_tsp_city(self.name, self.lat, self.longitude)
_exhaustive_search_initial_route = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11]
params = gsl_siman_params_t(200, 2000, 1.0, 1.0, 5000.0, 1.002, 0.5)
cities = _sarr([s_tsp_city('Santa Fe', 35.68, 105.95), s_tsp_city('Phoenix', 33.54, 112.07), s_tsp_city('Albuquerque', 35.12, 106.62), s_tsp_city('Clovis', 34.41, 103.2), s_tsp_city('Durango', 37.29, 107.87), s_tsp_city('Dallas', 32.79, 96.77), s_tsp_city('Tesuque', 35.77, 105.92), s_tsp_city('Grants', 35.15, 107.84), s_tsp_city('Los Alamos', 35.89, 106.28), s_tsp_city('Las Cruces', 32.34, 106.76), s_tsp_city('Cortez', 37.35, 108.58), s_tsp_city('Gallup', 35.52, 108.74)])
distance_matrix = [0.0] * 144
best_E = 1e+100
second_E = 1e+100
third_E = 1e+100
best_route = [0] * 12
second_route = [0] * 12
third_route = [0] * 12

def city_distance(c1, c2):
    earth_radius = 6375.0
    sla1 = _sin(c1.lat * 3.141592653589793 / 180.0)
    cla1 = _cos(c1.lat * 3.141592653589793 / 180.0)
    slo1 = _sin(c1.longitude * 3.141592653589793 / 180.0)
    clo1 = _cos(c1.longitude * 3.141592653589793 / 180.0)
    sla2 = _sin(c2.lat * 3.141592653589793 / 180.0)
    cla2 = _cos(c2.lat * 3.141592653589793 / 180.0)
    slo2 = _sin(c2.longitude * 3.141592653589793 / 180.0)
    clo2 = _cos(c2.longitude * 3.141592653589793 / 180.0)
    x1 = cla1 * clo1
    x2 = cla2 * clo2
    y1 = cla1 * slo1
    y2 = cla2 * slo2
    z1 = sla1
    z2 = sla2
    dot_product = x1 * x2 + y1 * y2 + z1 * z2
    angle = _acos(dot_product)
    return angle * earth_radius

def Etsp(xp):
    route = _pn(xp, 4, 0)
    route_b, route_o = route or _N
    E = 0.0
    for i in range(12):
        E += distance_matrix[12 * route_b[route_o + i] + route_b[route_o + (i + 1 & 18446744073709551615) % 12]]
    return E

def Mtsp(xp, yp):
    route1 = _pn(xp, 4, 0)
    route1_b, route1_o = route1 or _N
    route2 = _pn(yp, 4, 0)
    route2_b, route2_o = route2 or _N
    distance = 0.0
    for i in range(12):
        distance += 0 if route1_b[route1_o + i] == route2_b[route2_o + i] else 1
    return distance

def Stsp(r, xp, step_size):
    route = _pn(xp, 4, 0)
    route_b, route_o = route or _N
    step_size = 0.0
    x1 = gsl_rng_get(r) % 11 + 1
    while True:
        x2 = gsl_rng_get(r) % 11 + 1
        if not x2 == x1:
            break
    dummy = route_b[route_o + x1]
    route_b[route_o + x1] = route_b[route_o + x2]
    route_b[route_o + x2] = dummy

def Ptsp(xp):
    route = _pn(xp, 4, 0)
    route_b, route_o = route or _N
    _printf('  [')
    i = 0
    while i < 12:
        _printf(' %d ', route_b[route_o + i])
        i = i + 1 & 4294967295
    _printf(']  ')

def main():
    x_initial = [0] * 12
    r = gsl_rng_alloc(gsl_rng_env_setup())
    gsl_ieee_env_setup()
    prepare_distance_matrix()
    _printf('# initial order of cities:\n')
    i = 0
    while i < 12:
        _printf('# "%s"\n', cities[i].name)
        x_initial[i] = _i32(i)
        i = i + 1 & 4294967295
    _printf('# distance matrix is:\n')
    print_distance_matrix()
    _printf('# initial coordinates of cities (longitude and latitude)\n')
    i = 0
    while i < 13:
        _printf('###initial_city_coord: %g %g "%s"\n', -cities[x_initial[i % 12]].longitude, cities[x_initial[i % 12]].lat, cities[x_initial[i % 12]].name)
        i = i + 1 & 4294967295
    gsl_siman_solve(r, (x_initial, 0), Etsp, Stsp, Mtsp, Ptsp, None, None, None, 48, params)
    _printf('# final order of cities:\n')
    i = 0
    while i < 12:
        _printf('# "%s"\n', cities[x_initial[i]].name)
        i = i + 1 & 4294967295
    _printf('# final coordinates of cities (longitude and latitude)\n')
    i = 0
    while i < 13:
        _printf('###final_city_coord: %g %g %s\n', -cities[x_initial[i % 12]].longitude, cities[x_initial[i % 12]].lat, cities[x_initial[i % 12]].name)
        i = i + 1 & 4294967295
    _printf('# ')
    _fflush('stdout')
    _fflush('stdout')
    return 0

def prepare_distance_matrix():
    i = 0
    while i < 12:
        j = 0
        while j < 12:
            if i == j:
                dist = 0.0
            else:
                dist = city_distance(cities[i], cities[j])
            distance_matrix[12 * i + j] = dist
            j = j + 1 & 4294967295
        i = i + 1 & 4294967295

def print_distance_matrix():
    i = 0
    while i < 12:
        _printf('# ')
        j = 0
        while j < 12:
            _printf('%15.8f   ', distance_matrix[12 * i + j])
            j = j + 1 & 4294967295
        _printf('\n')
        i = i + 1 & 4294967295

def exhaustive_search():
    _printf('\n# ')
    _fflush('stdout')
    _fflush('stdout')
    do_all_perms((_exhaustive_search_initial_route, 0), 1)
    _printf('\n# ')
    _fflush('stdout')
    _fflush('stdout')
    _printf('# exhaustive best route: ')
    Ptsp((best_route, 0))
    _printf('\n# its energy is: %g\n', best_E)
    _printf('# exhaustive second_best route: ')
    Ptsp((second_route, 0))
    _printf('\n# its energy is: %g\n', second_E)
    _printf('# exhaustive third_best route: ')
    Ptsp((third_route, 0))
    _printf('\n# its energy is: %g\n', third_E)

def do_all_perms(route, n):
    global best_E, second_E, third_E
    if n & 18446744073709551615 == 11:
        E = Etsp(route)
        if E < best_E:
            third_E = second_E
            _cpy((third_route, 0), (second_route, 0), 12)
            second_E = best_E
            _cpy((second_route, 0), (best_route, 0), 12)
            best_E = E
            _cpy((best_route, 0), route, 12)
        elif E < second_E:
            third_E = second_E
            _cpy((third_route, 0), (second_route, 0), 12)
            second_E = E
            _cpy((second_route, 0), route, 12)
        elif E < third_E:
            third_E = E
            _cpy(route, (third_route, 0), 12)
    else:
        new_route = [0] * 12
        _cpy((new_route, 0), route, 12)
        j = n & 4294967295
        while j < 12:
            swap_tmp = new_route[j]
            new_route[j] = new_route[n]
            new_route[n] = swap_tmp
            do_all_perms((new_route, 0), n + 1)
            j = j + 1 & 4294967295
from .._err import gsl_ieee_env_setup
from ..rng.rng import gsl_rng_alloc
from ..rng.default import gsl_rng_env_setup
from ..rng.inline import gsl_rng_get
from ..siman.siman import gsl_siman_solve
