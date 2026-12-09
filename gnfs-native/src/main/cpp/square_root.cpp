#include "square_root.h"

#include <algorithm>
#include <stdexcept>
#include <string>
#include <utility>

namespace gnfs {
namespace {

BigInteger absolute(const BigInteger& value) { return value.absoluteValue(); }

BigInteger power(BigInteger base, unsigned int exponent) {
    BigInteger result("1");
    while (exponent != 0) {
        if ((exponent & 1U) != 0) result = result * base;
        exponent >>= 1U;
        if (exponent != 0) base = base * base;
    }
    return result;
}

BigInteger determinant(std::vector<std::vector<BigInteger>> matrix) {
    const std::size_t n = matrix.size();
    if (n == 0) return BigInteger("1");
    BigInteger previous("1");
    bool negate = false;
    for (std::size_t pivotIndex = 0; pivotIndex + 1 < n; ++pivotIndex) {
        std::size_t pivotRow = pivotIndex;
        while (pivotRow < n && matrix[pivotRow][pivotIndex].isZero()) ++pivotRow;
        if (pivotRow == n) return BigInteger();
        if (pivotRow != pivotIndex) {
            std::swap(matrix[pivotRow], matrix[pivotIndex]);
            negate = !negate;
        }
        const BigInteger pivot = matrix[pivotIndex][pivotIndex];
        for (std::size_t row = pivotIndex + 1; row < n; ++row) {
            for (std::size_t col = pivotIndex + 1; col < n; ++col) {
                BigInteger numerator = matrix[row][col] * pivot -
                    matrix[row][pivotIndex] * matrix[pivotIndex][col];
                matrix[row][col] = numerator.divideExact(previous);
            }
        }
        for (std::size_t row = pivotIndex + 1; row < n; ++row) matrix[row][pivotIndex] = BigInteger();
        previous = pivot;
    }
    BigInteger result = matrix[n - 1][n - 1];
    return negate ? BigInteger() - result : result;
}

BigInteger discriminant(const Polynomial& polynomial) {
    const auto& coefficients = polynomial.coefficients();
    const std::size_t d = coefficients.size() - 1;
    if (d == 0) throw std::invalid_argument("algebraic polynomial must have positive degree");
    const std::size_t size = 2 * d - 1;
    std::vector<BigInteger> descending(coefficients.rbegin(), coefficients.rend());
    std::vector<BigInteger> derivative;
    derivative.reserve(d);
    for (std::size_t i = d; i > 0; --i) {
        derivative.push_back(coefficients[i] * BigInteger(std::to_string(i)));
    }
    std::vector<std::vector<BigInteger>> sylvester(size, std::vector<BigInteger>(size));
    for (std::size_t row = 0; row < d - 1; ++row) {
        for (std::size_t col = 0; col <= d; ++col) sylvester[row][row + col] = descending[col];
    }
    for (std::size_t row = 0; row < d; ++row) {
        for (std::size_t col = 0; col < d; ++col) sylvester[d - 1 + row][row + col] = derivative[col];
    }
    BigInteger result = determinant(std::move(sylvester)).divideExact(coefficients.back());
    if (((d * (d - 1) / 2) & 1U) != 0) result = BigInteger() - result;
    return result;
}

}  // namespace

RationalSquareRoot computeRationalSquareRoot(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency) {
    BigInteger rationalProduct("1");
    bool rationalNegative = false;
    bool algebraicNegative = false;

    for (const std::size_t index : dependency.relationIndices) {
        if (index >= relations.size()) throw std::out_of_range("dependency relation index");
        const Relation& relation = relations[index];
        rationalNegative ^= relation.rationalNegative;
        algebraicNegative ^= relation.algebraicNegative;
        rationalProduct = rationalProduct *
            polynomials.rational.evaluateHomogeneous(relation.a, relation.b);
    }

    if (rationalNegative || algebraicNegative || rationalProduct.isNegative() ||
        rationalProduct.isZero()) {
        throw std::domain_error("dependency does not have positive square norms");
    }

    BigInteger root = rationalProduct.squareRootFloor();
    if (!(root * root == rationalProduct)) {
        throw std::logic_error("rational dependency product is not a perfect square");
    }

    const BigInteger leadingCoefficient = polynomials.algebraic.coefficients().back();
    BigInteger correction = leadingCoefficient *
        polynomials.algebraic.evaluateDerivative(polynomials.root);
    return {std::move(root), std::move(correction)};
}

BigInteger algebraicSquareRootCoefficientBound(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency) {
    const auto& coefficients = polynomials.algebraic.coefficients();
    const unsigned int degree = polynomials.algebraic.degree();
    const BigInteger leading = absolute(coefficients.back());
    if (leading.isZero()) throw std::invalid_argument("algebraic polynomial has zero leading coefficient");
    if (degree == 0 || discriminant(polynomials.algebraic).isZero()) {
        throw std::invalid_argument("algebraic polynomial must be squarefree");
    }

    BigInteger largestRatioCeiling;
    for (unsigned int i = 0; i < degree; ++i) {
        const BigInteger numerator = absolute(coefficients[i]);
        auto [quotient, remainder] = numerator.divideAndRemainder(leading);
        if (!remainder.isZero()) quotient = quotient + BigInteger("1");
        if (largestRatioCeiling < quotient) largestRatioCeiling = std::move(quotient);
    }
    const BigInteger rootRadius = largestRatioCeiling + BigInteger("1");

    BigInteger productBound("1");
    for (std::size_t index : dependency.relationIndices) {
        if (index >= relations.size()) throw std::out_of_range("dependency relation index");
        const Relation& relation = relations[index];
        const BigInteger linearBound = absolute(BigInteger(std::to_string(relation.a))) +
            BigInteger(std::to_string(relation.b)) * rootRadius;
        productBound = productBound * linearBound;
    }
    BigInteger rootValueBound = productBound.squareRootFloor();
    if (rootValueBound * rootValueBound < productBound) rootValueBound = rootValueBound + BigInteger("1");

    // Hadamard bounds each Vandermonde cofactor; |det(V)| >= |leading|^(-(d-1))
    // follows from the nonzero integer polynomial discriminant.
    const BigInteger d(std::to_string(degree));
    const BigInteger cofactorBound = power(d * power(rootRadius, degree - 1), degree - 1);
    const BigInteger inverseDeterminantBound = power(leading, degree - 1);
    return d * rootValueBound * cofactorBound * inverseDeterminantBound;
}

std::optional<BigInteger> tryExtractFactor(
    const BigInteger& n,
    const BigInteger& rationalRoot,
    const BigInteger& correctionAtRoot,
    const BigInteger& algebraicRootAtRoot) {
    if (n.isNegative() || n.isZero() || n == BigInteger("1")) {
        throw std::invalid_argument("modulus must be greater than one");
    }

    const BigInteger rationalResidue =
        (rationalRoot.modulo(n) * correctionAtRoot.modulo(n)).modulo(n);
    const BigInteger algebraicResidue = algebraicRootAtRoot.modulo(n);
    if (!((rationalResidue * rationalResidue).modulo(n) ==
          (algebraicResidue * algebraicResidue).modulo(n))) {
        return std::nullopt;
    }

    const BigInteger one("1");
    const BigInteger differenceGcd = BigInteger::gcd(algebraicResidue - rationalResidue, n);
    if (one < differenceGcd && differenceGcd < n) return differenceGcd;

    const BigInteger sumGcd = BigInteger::gcd(algebraicResidue + rationalResidue, n);
    if (one < sumGcd && sumGcd < n) return sumGcd;
    return std::nullopt;
}

}  // namespace gnfs
