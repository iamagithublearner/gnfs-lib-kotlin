#include "relation_sieve.h"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnfs {
namespace {

struct PrimeGroup final {
    std::uint32_t prime;
    BigInteger bigPrime;
    std::vector<std::uint32_t> roots;
};

using Factorization = std::vector<RelationFactor>;

std::vector<PrimeGroup> groupByPrime(const std::vector<PrimeIdeal>& factorBase) {
    std::vector<PrimeGroup> groups;
    for (const PrimeIdeal& ideal : factorBase) {
        if (groups.empty() || groups.back().prime != ideal.prime) {
            groups.push_back({ideal.prime, BigInteger(std::to_string(ideal.prime)), {}});
        }
        groups.back().roots.push_back(ideal.root);
    }
    return groups;
}

std::uint32_t positiveModulo(std::int64_t value, std::uint32_t modulus) {
    const std::int64_t remainder = value % modulus;
    return static_cast<std::uint32_t>(remainder < 0 ? remainder + modulus : remainder);
}

std::uint64_t powerMod(std::uint64_t value, std::uint64_t exponent, std::uint64_t modulus) {
    std::uint64_t result = 1;
    while (exponent != 0) {
        if ((exponent & 1) != 0) result = result * value % modulus;
        value = value * value % modulus;
        exponent >>= 1;
    }
    return result;
}

std::optional<Factorization> factorOverBase(
    const BigInteger& norm,
    std::int64_t a,
    std::uint32_t b,
    const Polynomial& polynomial,
    const std::vector<PrimeGroup>& factorBase,
    std::uint32_t largePrimeBound,
    const BigInteger& one) {
    if (norm.isZero()) return std::nullopt;
    BigInteger remaining = norm.absoluteValue();
    Factorization factors;

    for (const PrimeGroup& group : factorBase) {
        if (remaining.moduloUnsigned(group.prime) != 0) continue;
        const std::uint32_t bModPrime = b % group.prime;
        if (bModPrime == 0) return std::nullopt;

        const std::uint64_t inverseB = powerMod(bModPrime, group.prime - 2, group.prime);
        const std::uint32_t root = static_cast<std::uint32_t>(
            positiveModulo(a, group.prime) * inverseB % group.prime);
        if (!std::binary_search(group.roots.begin(), group.roots.end(), root)) {
            return std::nullopt;
        }

        std::uint32_t exponent = 0;
        while (remaining.moduloUnsigned(group.prime) == 0) {
            remaining = remaining.divideExact(group.bigPrime);
            ++exponent;
        }
        factors.push_back({group.prime, root, exponent});
    }

    if (!(remaining == one)) {
        const BigInteger largeBound(std::to_string(largePrimeBound));
        if (largePrimeBound == 0 || largeBound < remaining ||
            remaining.bitLength() > 32 || !remaining.isProbablePrime(10)) {
            return std::nullopt;
        }
        const std::uint32_t prime = static_cast<std::uint32_t>(std::stoul(remaining.toString()));
        if (prime <= 2 || b % prime == 0) return std::nullopt;
        const std::uint64_t inverseB = powerMod(b % prime, prime - 2, prime);
        const std::uint32_t root = static_cast<std::uint32_t>(
            positiveModulo(a, prime) * inverseB % prime);
        if (polynomial.evaluateModulo(root, prime) != 0) return std::nullopt;
        factors.push_back({prime, root, 1});
    }
    return factors;
}

void scoreLine(
    std::vector<double>& scores,
    const std::vector<PrimeIdeal>& factorBase,
    const Polynomial& polynomial,
    std::uint32_t b,
    std::uint32_t aLimit) {
    // ponytail: lift simple roots only to the sieve width; add large-prime handling for larger searches.
    for (const PrimeIdeal& ideal : factorBase) {
        const std::uint32_t prime = ideal.prime;
        if (b % prime == 0) continue;

        const double weight = std::log(static_cast<double>(prime));
        std::uint64_t modulus = prime;
        std::uint64_t root = ideal.root;
        const std::uint32_t derivative = polynomial.derivativeModulo(ideal.root, prime);
        for (;;) {
            const std::uint64_t residue = root * (b % modulus) % modulus;
            const std::uint64_t start = (residue + aLimit % modulus) % modulus;
            for (std::uint64_t index = start; index < scores.size(); index += modulus) {
                scores[index] += weight;
            }

            if (derivative == 0 || modulus > scores.size() / prime) break;
            const std::uint64_t nextModulus = modulus * prime;
            const std::uint32_t value = polynomial.evaluateModulo(
                static_cast<std::uint32_t>(root), static_cast<std::uint32_t>(nextModulus));
            if (value % modulus != 0) break;

            const std::uint64_t quotient = value / modulus;
            const std::uint64_t inverseDerivative = powerMod(derivative, prime - 2, prime);
            const std::uint64_t lift = (prime - quotient * inverseDerivative % prime) % prime;
            root += lift * modulus;
            modulus = nextModulus;
        }
    }
}

}  // namespace

std::vector<Relation> collectRelations(
    const PolynomialPair& polynomials,
    const FactorBases& factorBases,
    const RelationSieveOptions& options) {
    if (options.aLimit == 0 || options.bLimit == 0 || options.relationLimit == 0 ||
        !std::isfinite(options.logSlack) || options.logSlack < 0) {
        throw std::invalid_argument("invalid relation-sieve options");
    }
    if (options.aLimit > 500'000 || options.bLimit > 5'000 || options.relationLimit > 50'000 ||
        (static_cast<std::uint64_t>(options.aLimit) * 2 + 1) * options.bLimit > 5'000'000) {
        throw std::invalid_argument("relation-sieve region exceeds its Android memory limit");
    }
    if (factorBases.rational.empty() || factorBases.algebraic.empty()) {
        throw std::invalid_argument("relation sieve requires both factor bases");
    }

    const auto rationalBase = groupByPrime(factorBases.rational);
    const auto algebraicBase = groupByPrime(factorBases.algebraic);
    const BigInteger one("1");
    const double largePrimeSlack = options.largePrimeBound == 0
        ? 0.0 : std::log(static_cast<double>(options.largePrimeBound));
    const std::size_t width = static_cast<std::size_t>(options.aLimit) * 2 + 1;
    std::vector<Relation> relations;
    relations.reserve(options.relationLimit);

    for (std::uint32_t b = 1; b <= options.bLimit; ++b) {
        std::vector<double> rationalScores(width, 0.0);
        std::vector<double> algebraicScores(width, 0.0);
        scoreLine(rationalScores, factorBases.rational, polynomials.rational, b, options.aLimit);
        scoreLine(algebraicScores, factorBases.algebraic, polynomials.algebraic, b, options.aLimit);

        for (std::size_t index = 0; index < width; ++index) {
            const std::int64_t a = static_cast<std::int64_t>(index) - options.aLimit;
            if (std::gcd(static_cast<std::uint64_t>(a < 0 ? -a : a),
                         static_cast<std::uint64_t>(b)) != 1) {
                continue;
            }

            const BigInteger algebraicNorm = polynomials.algebraic.evaluateHomogeneous(a, b);
            const BigInteger rationalNorm = polynomials.rational.evaluateHomogeneous(a, b);
            if (algebraicNorm.isZero() || rationalNorm.isZero() ||
                algebraicScores[index] + options.logSlack + largePrimeSlack < algebraicNorm.logAbsoluteValue() ||
                rationalScores[index] + options.logSlack + largePrimeSlack < rationalNorm.logAbsoluteValue()) {
                continue;
            }

            auto rationalFactors = factorOverBase(
                rationalNorm, a, b, polynomials.rational, rationalBase,
                options.largePrimeBound, one);
            if (!rationalFactors) continue;
            auto algebraicFactors = factorOverBase(
                algebraicNorm, a, b, polynomials.algebraic, algebraicBase,
                options.largePrimeBound, one);
            if (!algebraicFactors) continue;

            relations.push_back({
                a,
                b,
                rationalNorm.isNegative(),
                algebraicNorm.isNegative(),
                std::move(*rationalFactors),
                std::move(*algebraicFactors),
            });
            if (relations.size() >= options.relationLimit) return relations;
        }
    }
    return relations;
}

}  // namespace gnfs
