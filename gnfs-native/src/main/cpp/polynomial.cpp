#include "polynomial.h"

#include <algorithm>
#include <limits>
#include <stdexcept>
#include <tuple>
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

BigInteger Polynomial::evaluateDerivative(const BigInteger& value) const {
    BigInteger result;
    for (unsigned int i = degree(); i > 0; --i) {
        result = result * value + coefficients_[i] * BigInteger(std::to_string(i));
    }
    return result;
}

BigInteger Polynomial::evaluateHomogeneous(std::int64_t a, std::uint32_t b) const {
    const unsigned int polynomialDegree = degree();
    std::vector<BigInteger> aPowers(polynomialDegree + 1);
    std::vector<BigInteger> bPowers(polynomialDegree + 1);
    aPowers[0] = BigInteger("1");
    bPowers[0] = BigInteger("1");

    const BigInteger bigA(std::to_string(a));
    const BigInteger bigB(std::to_string(b));
    for (unsigned int i = 1; i <= polynomialDegree; ++i) {
        aPowers[i] = aPowers[i - 1] * bigA;
        bPowers[i] = bPowers[i - 1] * bigB;
    }

    BigInteger result;
    for (unsigned int i = 0; i <= polynomialDegree; ++i) {
        result = result + coefficients_[i] * aPowers[i] * bPowers[polynomialDegree - i];
    }
    return result;
}

std::uint32_t Polynomial::derivativeModulo(
    std::uint32_t value,
    std::uint32_t modulus) const {
    if (modulus == 0) throw std::invalid_argument("modulus must be positive");
    value %= modulus;
    std::uint64_t result = 0;
    for (unsigned int i = degree(); i > 0; --i) {
        result = (result * value +
                  coefficients_[i].moduloUnsigned(modulus) * i) % modulus;
    }
    return static_cast<std::uint32_t>(result);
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

    const BigInteger minimumBase("2");
    BigInteger centralBase = n.nthRootFloor(targetDegree);
    if (centralBase < minimumBase) centralBase = minimumBase;
    BigInteger root;
    std::vector<BigInteger> coefficients;
    std::tuple<unsigned int, std::size_t, std::size_t, unsigned int> bestScore{
        std::numeric_limits<unsigned int>::max(),
        std::numeric_limits<std::size_t>::max(),
        std::numeric_limits<std::size_t>::max(),
        std::numeric_limits<unsigned int>::max(),
    };

    // ponytail: scan nearby bases and score coefficient sizes; Murphy-E optimization remains future work.
    for (int offset = -16; offset <= 16; ++offset) {
        BigInteger candidate = centralBase + BigInteger(std::to_string(offset));
        if (candidate < minimumBase) continue;
        std::vector<BigInteger> candidateCoefficients;
        BigInteger remaining = n;
        while (!remaining.isZero()) {
            auto [quotient, remainder] = remaining.divideAndRemainder(candidate);
            candidateCoefficients.push_back(std::move(remainder));
            remaining = std::move(quotient);
        }
        const unsigned int candidateDegree = static_cast<unsigned int>(candidateCoefficients.size() - 1);
        unsigned int maximumCoefficientBits = 0;
        std::size_t totalCoefficientBits = 0;
        for (const BigInteger& coefficient : candidateCoefficients) {
            maximumCoefficientBits = std::max(
                maximumCoefficientBits, static_cast<unsigned int>(coefficient.bitLength()));
            totalCoefficientBits += coefficient.bitLength();
        }
        const unsigned int degreeDistance = candidateDegree > targetDegree
            ? candidateDegree - targetDegree : targetDegree - candidateDegree;
        const unsigned int baseDistance = static_cast<unsigned int>(offset < 0 ? -offset : offset);
        const auto score = std::make_tuple(
            degreeDistance, maximumCoefficientBits, totalCoefficientBits, baseDistance);
        if (score < bestScore) {
            bestScore = score;
            root = std::move(candidate);
            coefficients = std::move(candidateCoefficients);
        }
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
