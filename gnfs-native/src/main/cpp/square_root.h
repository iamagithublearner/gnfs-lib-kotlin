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

// Bounds every coefficient of an integral power-basis root T with T(alpha)^2
// equal to the selected relation product. Throws if the defining polynomial
// is not squarefree. This is a conservative bound for reconstruction, not a
// proof that such an integral root exists.
[[nodiscard]] BigInteger algebraicSquareRootCoefficientBound(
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
