#!/bin/sh
set -eu

repo_root=$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)
test_binary=$(mktemp "${TMPDIR:-/tmp}/gnfs-native-smoke.XXXXXX")
trap 'rm -f "$test_binary"' EXIT HUP INT TERM

if [ -n "${GMP_PREFIX:-}" ]; then
    gmp_include="$GMP_PREFIX/include"
    gmp_library="$GMP_PREFIX/lib"
elif [ -f /opt/homebrew/opt/gmp/include/gmp.h ]; then
    gmp_include=/opt/homebrew/opt/gmp/include
    gmp_library=/opt/homebrew/opt/gmp/lib
else
    gmp_include=/usr/include
    gmp_library=/usr/lib
fi

"${CXX:-c++}" -std=c++20 -O2 \
    -I"$gmp_include" \
    -I"$repo_root/gnfs-native/src/main/cpp" \
    "$repo_root/gnfs-native/src/test/cpp/factorization_smoke.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/big_integer.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/polynomial.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/finite_field.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/factor_base.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/relation_sieve.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/relation_filter.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/linear_algebra.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/square_root.cpp" \
    "$repo_root/gnfs-native/src/main/cpp/factorization.cpp" \
    -L"$gmp_library" -Wl,-rpath,"$gmp_library" -lgmp -o "$test_binary"

"$test_binary"
