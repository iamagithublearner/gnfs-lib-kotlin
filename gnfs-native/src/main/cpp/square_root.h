#pragma once

#include "relation_sieve.h"

#include <optional>

namespace gnfs {

struct RationalSquareRoot final {
    BigInteger root;
    BigInteger correctionAtRoot;
};

struct PadicSquareRoot final {
    std::uint32_t prime;
    BigInteger modulus;
    BigInteger coefficientBound;
    std::vector<BigInteger> coefficients;
};

struct ReconstructedAlgebraicSquareRoot final {
    std::vector<BigInteger> coefficients;
    BigInteger valueAtRoot;
};

[[nodiscard]] RationalSquareRoot computeRationalSquareRoot(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency);

// Bounds an integral power-basis root T with T(alpha)^2 equal to
// (c_d f'(alpha))^2 times the selected relation product. Throws if f is not
// squarefree. It does not prove that such an integral root exists.
[[nodiscard]] BigInteger algebraicSquareRootCoefficientBound(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency);

// Lifts sqrt((c_d f'(alpha))^2 * product(a-b*alpha)) until the modulus
// exceeds twice coefficientBound, allowing centered coefficient recovery.
// Returns no value when the chosen inert prime gives a nonsquare residue.
[[nodiscard]] std::optional<PadicSquareRoot> liftAlgebraicSquareRoot(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency,
    std::uint32_t prime,
    const BigInteger& coefficientBound);

// Centers the lifted coefficients, evaluates T(m) modulo n, and verifies the
// resulting square-root witness against the selected relation dependency.
[[nodiscard]] ReconstructedAlgebraicSquareRoot reconstructAlgebraicSquareRoot(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency,
    const PadicSquareRoot& lifted,
    const BigInteger& n);

// The algebraic root must satisfy T(alpha)^2 = (c_d f'(alpha))^2 * product(alpha_i).
[[nodiscard]] std::optional<BigInteger> tryExtractFactor(
    const BigInteger& n,
    const BigInteger& rationalRoot,
    const BigInteger& correctionAtRoot,
    const BigInteger& algebraicRootAtRoot);

}  // namespace gnfs
