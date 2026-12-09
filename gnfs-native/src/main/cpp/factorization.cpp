#include "factorization.h"

#include "finite_field.h"

#include <stdexcept>
#include <string>

namespace gnfs {
namespace {

bool isPrime(std::uint32_t value) {
    if (value < 2) return false;
    if ((value & 1U) == 0) return value == 2;
    for (std::uint32_t divisor = 3;
         static_cast<std::uint64_t>(divisor) * divisor <= value;
         divisor += 2) {
        if (value % divisor == 0) return false;
    }
    return true;
}

std::optional<FiniteField> inertField(const Polynomial& polynomial, std::uint32_t prime) {
    const BigInteger modulus(std::to_string(prime));
    const BigInteger leading = polynomial.coefficients().back().modulo(modulus);
    if (leading.isZero()) return std::nullopt;
    const BigInteger inverseLeading = leading.inverseModulo(modulus);

    std::vector<std::uint32_t> monic;
    monic.reserve(polynomial.coefficients().size());
    for (const BigInteger& coefficient : polynomial.coefficients()) {
        const BigInteger normalized = (coefficient * inverseLeading).modulo(modulus);
        monic.push_back(static_cast<std::uint32_t>(normalized.moduloUnsigned(prime)));
    }
    try {
        return FiniteField(prime, std::move(monic));
    } catch (const std::invalid_argument&) {
        return std::nullopt;
    }
}

std::optional<BigInteger> trialFactor(const BigInteger& n, std::uint32_t bound) {
    if (n.moduloUnsigned(2) == 0) return BigInteger("2");
    for (std::uint32_t candidate = 3; candidate <= bound; candidate += 2) {
        if (!isPrime(candidate) || n.moduloUnsigned(candidate) != 0) continue;
        return BigInteger(std::to_string(candidate));
    }
    return std::nullopt;
}

}  // namespace

std::optional<BigInteger> findNontrivialFactor(
    const BigInteger& n,
    const FactorizationOptions& options) {
    if (n.isNegative() || n < BigInteger("2")) {
        throw std::invalid_argument("factorization requires n >= 2");
    }
    if (options.factorBaseBound < 2 || options.inertPrimeSearchBound < 3 ||
        options.maxInertPrimeAttempts == 0) {
        throw std::invalid_argument("invalid factorization options");
    }
    if (auto factor = trialFactor(n, 1'000); factor && *factor < n) return factor;
    if (n.isProbablePrime()) return std::nullopt;

    const PolynomialPair polynomials = selectBaseMPolynomial(n, options.targetDegree);
    const FactorBases factorBases = generateFactorBases(polynomials, options.factorBaseBound);
    RelationSieveOptions sieveOptions = options.relationSieve;
    if (sieveOptions.largePrimeBound == 0) sieveOptions.largePrimeBound = options.largePrimeBound;
    const std::vector<Relation> relations = collectRelations(
        polynomials, factorBases, sieveOptions);
    const FilteredRelationMatrix matrix = filterSingletonColumns(relations);
    const std::vector<RelationDependency> dependencies = findDependencies(
        matrix, options.linearAlgebra);

    for (const RelationDependency& dependency : dependencies) {
        RationalSquareRoot rationalRoot;
        BigInteger coefficientBound;
        try {
            rationalRoot = computeRationalSquareRoot(polynomials, matrix.relations, dependency);
            coefficientBound = algebraicSquareRootCoefficientBound(
                polynomials, matrix.relations, dependency);
        } catch (const std::exception&) {
            continue;
        }

        std::size_t primeAttempts = 0;
        for (std::uint64_t candidate = 3;
             candidate <= options.inertPrimeSearchBound &&
             primeAttempts < options.maxInertPrimeAttempts;
             candidate += 2) {
            const auto prime = static_cast<std::uint32_t>(candidate);
            if (!isPrime(prime)) continue;
            ++primeAttempts;

            auto field = inertField(polynomials.algebraic, prime);
            if (!field) continue;

            const auto lifted = liftAlgebraicSquareRoot(
                polynomials, matrix.relations, dependency, prime, coefficientBound);
            if (!lifted) continue;

            ReconstructedAlgebraicSquareRoot algebraicRoot;
            try {
                algebraicRoot = reconstructAlgebraicSquareRoot(
                    polynomials, matrix.relations, dependency, *lifted, n);
            } catch (const std::logic_error&) {
                continue;
            }
            const auto factor = tryExtractFactor(
                n, rationalRoot.root, rationalRoot.correctionAtRoot, algebraicRoot.valueAtRoot);
            if (factor) return factor;
        }
    }
    return std::nullopt;
}

}  // namespace gnfs
