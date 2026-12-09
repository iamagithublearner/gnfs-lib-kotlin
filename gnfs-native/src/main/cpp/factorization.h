#pragma once

#include "square_root.h"

namespace gnfs {

struct FactorizationOptions final {
    unsigned int targetDegree = 3;
    std::uint32_t factorBaseBound = 1'000;
    std::uint32_t largePrimeBound = 10'000;
    std::uint32_t inertPrimeSearchBound = 100'000;
    std::size_t maxInertPrimeAttempts = 128;
    RelationSieveOptions relationSieve;
    LinearAlgebraOptions linearAlgebra;
};

[[nodiscard]] std::optional<BigInteger> findNontrivialFactor(
    const BigInteger& n,
    const FactorizationOptions& options = {});

}  // namespace gnfs
