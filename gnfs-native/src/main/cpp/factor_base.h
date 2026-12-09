#pragma once

#include "polynomial.h"

#include <cstdint>
#include <vector>

namespace gnfs {

struct PrimeIdeal final {
    std::uint32_t prime;
    std::uint32_t root;
};

struct FactorBases final {
    std::vector<PrimeIdeal> rational;
    std::vector<PrimeIdeal> algebraic;
};

[[nodiscard]] FactorBases generateFactorBases(
    const PolynomialPair& polynomials,
    std::uint32_t primeBound);

}  // namespace gnfs
