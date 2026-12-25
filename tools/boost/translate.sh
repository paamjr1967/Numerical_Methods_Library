#!/bin/sh
# Translates Boost.Math to Python.  Linux with g++ and the development files of Clang 18.  Part of Numerical_Methods_Library, MIT License.
# usage: BOOST_HOME=/path/to/math-boost-1.93.0 BOOST_WORK=/path/to/work sh tools/boost/translate.sh [compare]
set -e
H=$(cd "$(dirname "$0")" && pwd); S=$(cd "$BOOST_HOME" && pwd); mkdir -p "$BOOST_WORK"; W=$(cd "$BOOST_WORK" && pwd); R=$H/../../src/nmlib; L=/usr/lib/llvm-18
FL="-std=c++17 -I$S/include -I$H/eigen -DBOOST_MATH_STANDALONE -DNDEBUG -DBOOST_DISABLE_ASSERTS -DBOOST_MATH_PROMOTE_DOUBLE_POLICY=false -DBOOST_MATH_NO_LONG_DOUBLE_MATH_FUNCTIONS -DBOOST_MATH_SPECIAL_FUNCTIONS_LANCZOS_SSE2 -DBOOST_MATH_DISABLE_FLOAT128 -DBOOST_MATH_ASSERT_UNDEFINED_POLICY=false -w"
[ -x "$W/cxxast" ] || g++ -std=c++17 -O1 -fno-rtti -w $(llvm-config-18 --cxxflags | sed 's/-std=[^ ]*//;s/-DNDEBUG//') "$H/cxxast.cpp" -o "$W/cxxast" -L$L/lib -l:libclang-cpp.so.18.1 -l:libLLVM.so.18.1
cd "$W"; cp "$H/algorithms.hpp" .; python3 "$H/mkdrv.py" .
./cxxast driver.cpp ast.jsonl $FL -resource-dir $L/lib/clang/18
rm -rf out; python3 "$H/cxx2py.py" ast.jsonl out/boost "$S/include"; cp "$H/_rt.py" "$H/_own.py" out/boost/; cp "$S/LICENSE" out/boost/LICENSE_1_0.txt
if [ "$1" = compare ]; then                                  # bit by bit comparison with the C++ library
  python3 "$H/mkref.py" .; g++ $FL -O2 -ffp-contract=off -fPIC -shared ref.cpp -o libref.so
  python3 -W ignore "$H/compare.py" . 60; python3 -W ignore "$H/compare_forms.py" . 5
fi
rm -rf "$R/boost"; cp -r out/boost "$R/boost"; find "$R/boost" -name __pycache__ -prune -exec rm -rf {} +
python3 "$H/make_catalog.py" meta.json "$R/boost/api.py" "$R/data/boost.json"
