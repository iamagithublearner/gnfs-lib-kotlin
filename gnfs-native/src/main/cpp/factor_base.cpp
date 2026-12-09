#include "factor_base.h"

#include <algorithm>
#include <random>
#include <stdexcept>
#include <utility>

namespace gnfs {
namespace {

using ModPolynomial = std::vector<std::uint64_t>;
using Prime = std::uint64_t;

void trim(ModPolynomial& value) {
    while (!value.empty() && value.back() == 0) value.pop_back();
}

Prime addMod(Prime lhs, Prime rhs, Prime prime) {
    return (lhs + rhs) % prime;
}

Prime subtractMod(Prime lhs, Prime rhs, Prime prime) {
    return lhs >= rhs ? lhs - rhs : prime - (rhs - lhs);
}

Prime multiplyMod(Prime lhs, Prime rhs, Prime prime) {
    return (lhs * rhs) % prime;
}

Prime powerMod(Prime value, Prime exponent, Prime prime) {
    Prime result = 1;
    while (exponent != 0) {
        if ((exponent & 1) != 0) result = multiplyMod(result, value, prime);
        value = multiplyMod(value, value, prime);
        exponent >>= 1;
    }
    return result;
}

ModPolynomial subtract(const ModPolynomial& lhs, const ModPolynomial& rhs, Prime prime) {
    ModPolynomial result(std::max(lhs.size(), rhs.size()), 0);
    for (std::size_t i = 0; i < result.size(); ++i) {
        const Prime left = i < lhs.size() ? lhs[i] : 0;
        const Prime right = i < rhs.size() ? rhs[i] : 0;
        result[i] = subtractMod(left, right, prime);
    }
    trim(result);
    return result;
}

ModPolynomial remainder(ModPolynomial dividend, const ModPolynomial& divisor, Prime prime) {
    if (divisor.empty()) throw std::domain_error("polynomial division by zero");
    const Prime inverseLeading = powerMod(divisor.back(), prime - 2, prime);
    while (dividend.size() >= divisor.size()) {
        const std::size_t offset = dividend.size() - divisor.size();
        const Prime factor = multiplyMod(dividend.back(), inverseLeading, prime);
        for (std::size_t i = 0; i < divisor.size(); ++i) {
            dividend[offset + i] = subtractMod(
                dividend[offset + i], multiplyMod(factor, divisor[i], prime), prime);
        }
        trim(dividend);
    }
    return dividend;
}

ModPolynomial multiplyRemainder(
    const ModPolynomial& lhs,
    const ModPolynomial& rhs,
    const ModPolynomial& modulus,
    Prime prime) {
    if (lhs.empty() || rhs.empty()) return {};
    ModPolynomial product(lhs.size() + rhs.size() - 1, 0);
    for (std::size_t i = 0; i < lhs.size(); ++i) {
        for (std::size_t j = 0; j < rhs.size(); ++j) {
            product[i + j] = addMod(
                product[i + j], multiplyMod(lhs[i], rhs[j], prime), prime);
        }
    }
    return remainder(std::move(product), modulus, prime);
}

ModPolynomial powerRemainder(
    ModPolynomial value,
    Prime exponent,
    const ModPolynomial& modulus,
    Prime prime) {
    ModPolynomial result{1};
    value = remainder(std::move(value), modulus, prime);
    while (exponent != 0) {
        if ((exponent & 1) != 0) {
            result = multiplyRemainder(result, value, modulus, prime);
        }
        value = multiplyRemainder(value, value, modulus, prime);
        exponent >>= 1;
    }
    return result;
}

ModPolynomial gcd(ModPolynomial lhs, ModPolynomial rhs, Prime prime) {
    while (!rhs.empty()) {
        ModPolynomial next = remainder(std::move(lhs), rhs, prime);
        lhs = std::move(rhs);
        rhs = std::move(next);
    }
    if (lhs.empty()) return lhs;
    const Prime inverseLeading = powerMod(lhs.back(), prime - 2, prime);
    for (Prime& coefficient : lhs) {
        coefficient = multiplyMod(coefficient, inverseLeading, prime);
    }
    return lhs;
}

std::pair<ModPolynomial, ModPolynomial> dividePolynomial(
    ModPolynomial dividend,
    const ModPolynomial& divisor,
    Prime prime) {
    if (divisor.empty()) throw std::domain_error("polynomial division by zero");
    ModPolynomial quotient(
        dividend.size() >= divisor.size() ? dividend.size() - divisor.size() + 1 : 0, 0);
    const Prime inverseLeading = powerMod(divisor.back(), prime - 2, prime);
    while (dividend.size() >= divisor.size()) {
        const std::size_t offset = dividend.size() - divisor.size();
        const Prime factor = multiplyMod(dividend.back(), inverseLeading, prime);
        quotient[offset] = factor;
        for (std::size_t i = 0; i < divisor.size(); ++i) {
            dividend[offset + i] = subtractMod(
                dividend[offset + i], multiplyMod(factor, divisor[i], prime), prime);
        }
        trim(dividend);
    }
    trim(quotient);
    return {std::move(quotient), std::move(dividend)};
}

void splitLinearFactors(
    const ModPolynomial& polynomial,
    Prime prime,
    std::mt19937_64& random,
    std::vector<std::uint32_t>& roots) {
    if (polynomial.size() <= 1) return;
    if (polynomial.size() == 2) {
        roots.push_back(static_cast<std::uint32_t>(
            polynomial[0] == 0 ? 0 : prime - polynomial[0]));
        return;
    }

    std::uniform_int_distribution<Prime> coefficient(0, prime - 1);
    for (int attempt = 0; attempt < 128; ++attempt) {
        ModPolynomial randomPolynomial(polynomial.size() - 1);
        for (Prime& value : randomPolynomial) value = coefficient(random);
        trim(randomPolynomial);

        ModPolynomial character = powerRemainder(
            std::move(randomPolynomial), (prime - 1) / 2, polynomial, prime);
        if (character.empty()) character.push_back(prime - 1);
        else character[0] = subtractMod(character[0], 1, prime);

        ModPolynomial factor = gcd(polynomial, std::move(character), prime);
        if (factor.size() <= 1 || factor.size() == polynomial.size()) continue;

        auto [quotient, remainderValue] = dividePolynomial(polynomial, factor, prime);
        if (!remainderValue.empty()) throw std::logic_error("finite-field split was not exact");
        splitLinearFactors(factor, prime, random, roots);
        splitLinearFactors(quotient, prime, random, roots);
        return;
    }
    throw std::runtime_error("failed to split finite-field roots");
}

ModPolynomial reducePolynomial(const Polynomial& polynomial, Prime prime) {
    ModPolynomial result;
    result.reserve(polynomial.coefficients().size());
    for (const BigInteger& coefficient : polynomial.coefficients()) {
        result.push_back(coefficient.moduloUnsigned(static_cast<unsigned long>(prime)));
    }
    trim(result);
    return result;
}

std::vector<std::uint32_t> rootsModuloPrime(
    const Polynomial& polynomial,
    Prime prime,
    std::mt19937_64& random) {
    ModPolynomial reduced = reducePolynomial(polynomial, prime);
    if (reduced.size() <= 1) return {};

    std::vector<std::uint32_t> roots;
    // ponytail: scan small fields directly; reserve Cantor-Zassenhaus above 1,000.
    if (prime <= 1'000) {
        for (std::uint32_t candidate = 0; candidate < prime; ++candidate) {
            if (polynomial.evaluateModulo(candidate, prime) == 0) roots.push_back(candidate);
        }
        return roots;
    }

    const ModPolynomial x{0, 1};
    ModPolynomial xToPMinusX = subtract(
        powerRemainder(x, prime, reduced, prime), x, prime);
    ModPolynomial linearPart = gcd(std::move(reduced), std::move(xToPMinusX), prime);

    splitLinearFactors(linearPart, prime, random, roots);
    std::sort(roots.begin(), roots.end());
    roots.erase(std::unique(roots.begin(), roots.end()), roots.end());
    return roots;
}

std::vector<std::uint32_t> primesUpTo(std::uint32_t bound) {
    if (bound < 2) return {};
    // ponytail: 10M cap keeps the sieve within Android memory; use a segmented sieve to raise it.
    if (bound > 10'000'000) throw std::invalid_argument("factor-base bound exceeds 10,000,000");

    std::vector<bool> composite(static_cast<std::size_t>(bound) + 1, false);
    for (std::uint64_t value = 2; value * value <= bound; ++value) {
        if (composite[value]) continue;
        for (std::uint64_t multiple = value * value; multiple <= bound; multiple += value) {
            composite[multiple] = true;
        }
    }

    std::vector<std::uint32_t> primes;
    for (std::uint32_t value = 2; value <= bound; ++value) {
        if (!composite[value]) primes.push_back(value);
    }
    return primes;
}

void appendRoots(
    std::vector<PrimeIdeal>& factorBase,
    const Polynomial& polynomial,
    std::uint32_t prime,
    std::mt19937_64& random,
    bool requireSimpleRoots) {
    for (const std::uint32_t root : rootsModuloPrime(polynomial, prime, random)) {
        if (polynomial.evaluateModulo(root, prime) != 0) {
            throw std::logic_error("factor-base root verification failed");
        }
        if (requireSimpleRoots && polynomial.derivativeModulo(root, prime) == 0) continue;
        factorBase.push_back({prime, root});
    }
}

}  // namespace

FactorBases generateFactorBases(const PolynomialPair& polynomials, std::uint32_t primeBound) {
    const BigInteger n = polynomials.algebraic.evaluate(polynomials.root);
    FactorBases result;
    std::mt19937_64 random(0x474e465346414354ULL);
    for (const std::uint32_t prime : primesUpTo(primeBound)) {
        if (n.moduloUnsigned(prime) == 0) continue;
        appendRoots(result.rational, polynomials.rational, prime, random, false);
        appendRoots(result.algebraic, polynomials.algebraic, prime, random, true);
    }
    return result;
}

}  // namespace gnfs
