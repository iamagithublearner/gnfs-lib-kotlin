#pragma once

#include "big_integer.h"

#include <cstdint>
#include <string>
#include <vector>

namespace gnfs {

class Polynomial final {
public:
    explicit Polynomial(std::vector<BigInteger> coefficients);

    [[nodiscard]] unsigned int degree() const noexcept;
    [[nodiscard]] const std::vector<BigInteger>& coefficients() const noexcept;
    [[nodiscard]] BigInteger evaluate(const BigInteger& value) const;
    [[nodiscard]] BigInteger evaluateDerivative(const BigInteger& value) const;
    [[nodiscard]] BigInteger evaluateHomogeneous(std::int64_t a, std::uint32_t b) const;
    [[nodiscard]] std::uint32_t derivativeModulo(
        std::uint32_t value,
        std::uint32_t modulus) const;
    [[nodiscard]] std::uint32_t evaluateModulo(
        std::uint32_t value,
        std::uint32_t modulus) const;

private:
    std::vector<BigInteger> coefficients_;
};

struct PolynomialPair final {
    Polynomial algebraic;
    Polynomial rational;
    BigInteger root;
};

// Uses targetDegree to choose m near n^(1/d); the returned degree can vary.
// The base-m polynomial is valid but not size-optimized.
[[nodiscard]] PolynomialPair selectBaseMPolynomial(
    const BigInteger& n,
    unsigned int targetDegree);

}  // namespace gnfs
