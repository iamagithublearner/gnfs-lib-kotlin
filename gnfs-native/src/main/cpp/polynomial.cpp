#include "polynomial.h"

#include <stdexcept>
#include <utility>

namespace gnfs {

Polynomial::Polynomial(std::vector<BigInteger> coefficients)
    : coefficients_(std::move(coefficients)) {
    if (coefficients_.empty()) throw std::invalid_argument("polynomial needs coefficients");
    while (coefficients_.size() > 1 && coefficients_.back().isZero()) {
        coefficients_.pop_back();
    }
}

unsigned int Polynomial::degree() const noexcept {
    return static_cast<unsigned int>(coefficients_.size() - 1);
}

const std::vector<BigInteger>& Polynomial::coefficients() const noexcept {
    return coefficients_;
}

BigInteger Polynomial::evaluate(const BigInteger& value) const {
    BigInteger result;
    for (auto coefficient = coefficients_.rbegin(); coefficient != coefficients_.rend(); ++coefficient) {
        result = result * value + *coefficient;
    }
    return result;
}

std::uint32_t Polynomial::evaluateModulo(
    std::uint32_t value,
    std::uint32_t modulus) const {
    if (modulus == 0) throw std::invalid_argument("modulus must be positive");
    value %= modulus;
    std::uint64_t result = 0;
    for (auto coefficient = coefficients_.rbegin(); coefficient != coefficients_.rend(); ++coefficient) {
        result = (result * value + coefficient->moduloUnsigned(modulus)) % modulus;
    }
    return static_cast<std::uint32_t>(result);
}

PolynomialPair selectBaseMPolynomial(const BigInteger& n, unsigned int targetDegree) {
    const BigInteger one("1");
    if (n.isNegative() || n == one || n.isZero()) {
        throw std::invalid_argument("polynomial selection requires n > 1");
    }
    if (targetDegree < 2 || targetDegree > 16) {
        throw std::invalid_argument("target degree must be between 2 and 16");
    }

    BigInteger root = n.nthRootFloor(targetDegree);
    const BigInteger two("2");
    if (root < two) root = two;

    // ponytail: base-m digits only; add skewness and Murphy-E search for large inputs.
    std::vector<BigInteger> coefficients;
    BigInteger remaining = n;
    while (!remaining.isZero()) {
        auto [quotient, remainder] = remaining.divideAndRemainder(root);
        coefficients.push_back(std::move(remainder));
        remaining = std::move(quotient);
    }

    std::vector<BigInteger> rationalCoefficients;
    rationalCoefficients.emplace_back(BigInteger() - root);
    rationalCoefficients.emplace_back(one);

    PolynomialPair result{
        Polynomial(std::move(coefficients)),
        Polynomial(std::move(rationalCoefficients)),
        std::move(root),
    };

    if (result.algebraic.evaluate(result.root) != n ||
        !result.rational.evaluate(result.root).isZero()) {
        throw std::logic_error("base-m polynomial invariant failed");
    }
    return result;
}

}  // namespace gnfs
