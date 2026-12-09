#pragma once

#include "relation_sieve.h"

#include <optional>

namespace gnfs {

struct RationalSquareRoot final {
    BigInteger root;
    BigInteger correctionAtRoot;
};

[[nodiscard]] RationalSquareRoot computeRationalSquareRoot(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency);

// The algebraic root must satisfy T(alpha)^2 = (c_d f'(alpha))^2 * product(alpha_i).
[[nodiscard]] std::optional<BigInteger> tryExtractFactor(
    const BigInteger& n,
    const BigInteger& rationalRoot,
    const BigInteger& correctionAtRoot,
    const BigInteger& algebraicRootAtRoot);

}  // namespace gnfs
