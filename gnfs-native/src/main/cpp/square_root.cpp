#include "square_root.h"

#include "finite_field.h"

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

class PadicRing final {
public:
    PadicRing(const Polynomial& polynomial, BigInteger modulus)
        : modulus_(std::move(modulus)), degree_(polynomial.degree()) {
        const auto& coefficients = polynomial.coefficients();
        const BigInteger inverseLeading = coefficients.back().inverseModulo(modulus_);
        modulusPolynomial_.reserve(degree_ + 1);
        for (const BigInteger& coefficient : coefficients) {
            modulusPolynomial_.push_back((coefficient * inverseLeading).modulo(modulus_));
        }
    }

    [[nodiscard]] std::vector<BigInteger> element(std::vector<BigInteger> coefficients) const {
        for (auto& coefficient : coefficients) coefficient = coefficient.modulo(modulus_);
        return reduce(std::move(coefficients));
    }

    [[nodiscard]] std::vector<BigInteger> add(
        const std::vector<BigInteger>& lhs,
        const std::vector<BigInteger>& rhs) const {
        std::vector<BigInteger> result(degree_);
        for (unsigned int i = 0; i < degree_; ++i) {
            result[i] = (lhs[i] + rhs[i]).modulo(modulus_);
        }
        return result;
    }

    [[nodiscard]] std::vector<BigInteger> subtract(
        const std::vector<BigInteger>& lhs,
        const std::vector<BigInteger>& rhs) const {
        std::vector<BigInteger> result(degree_);
        for (unsigned int i = 0; i < degree_; ++i) {
            result[i] = (lhs[i] - rhs[i]).modulo(modulus_);
        }
        return result;
    }

    [[nodiscard]] std::vector<BigInteger> multiply(
        const std::vector<BigInteger>& lhs,
        const std::vector<BigInteger>& rhs) const {
        std::vector<BigInteger> product(2 * degree() - 1);
        for (unsigned int i = 0; i < degree_; ++i) {
            for (unsigned int j = 0; j < degree_; ++j) {
                product[i + j] = (product[i + j] + lhs[i] * rhs[j]).modulo(modulus_);
            }
        }
        return reduce(std::move(product));
    }

    [[nodiscard]] const std::vector<BigInteger>& modulusPolynomial() const noexcept {
        return modulusPolynomial_;
    }

private:
    BigInteger modulus_;
    unsigned int degree_;
    std::vector<BigInteger> modulusPolynomial_;

    [[nodiscard]] unsigned int degree() const noexcept { return degree_; }

    [[nodiscard]] std::vector<BigInteger> reduce(std::vector<BigInteger> values) const {
        for (std::size_t k = values.size(); k-- > degree_;) {
            const BigInteger lead = values[k].modulo(modulus_);
            for (unsigned int j = 0; j < degree_; ++j) {
                values[k - degree_ + j] =
                    (values[k - degree_ + j] - lead * modulusPolynomial_[j]).modulo(modulus_);
            }
        }
        values.resize(degree_);
        for (auto& value : values) value = value.modulo(modulus_);
        return values;
    }
};

std::vector<BigInteger> algebraicTarget(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency,
    const PadicRing& ring) {
    std::vector<BigInteger> product(polynomials.algebraic.degree());
    product[0] = BigInteger("1");
    for (std::size_t index : dependency.relationIndices) {
        if (index >= relations.size()) throw std::out_of_range("dependency relation index");
        const Relation& relation = relations[index];
        std::vector<BigInteger> linear{BigInteger(std::to_string(relation.a)),
            BigInteger() - BigInteger(std::to_string(relation.b))};
        product = ring.multiply(product, ring.element(std::move(linear)));
    }

    const auto& coefficients = polynomials.algebraic.coefficients();
    std::vector<BigInteger> correction(polynomials.algebraic.degree());
    for (unsigned int i = 1; i <= polynomials.algebraic.degree(); ++i) {
        correction[i - 1] = coefficients.back() * coefficients[i] * BigInteger(std::to_string(i));
    }
    const auto correctionElement = ring.element(std::move(correction));
    return ring.multiply(product, ring.multiply(correctionElement, correctionElement));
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
    BigInteger derivativeBound;
    BigInteger rootPower("1");
    for (unsigned int i = 1; i <= degree; ++i) {
        derivativeBound = derivativeBound + absolute(coefficients[i]) *
            BigInteger(std::to_string(i)) * rootPower;
        rootPower = rootPower * rootRadius;
    }
    const BigInteger correctionBound = leading * derivativeBound;
    productBound = productBound * correctionBound * correctionBound;
    BigInteger rootValueBound = productBound.squareRootFloor();
    if (rootValueBound * rootValueBound < productBound) rootValueBound = rootValueBound + BigInteger("1");

    // Hadamard bounds each Vandermonde cofactor; |det(V)| >= |leading|^(-(d-1))
    // follows from the nonzero integer polynomial discriminant.
    const BigInteger d(std::to_string(degree));
    const BigInteger cofactorBound = power(d * power(rootRadius, degree - 1), degree - 1);
    const BigInteger inverseDeterminantBound = power(leading, degree - 1);
    return d * rootValueBound * cofactorBound * inverseDeterminantBound;
}

std::optional<PadicSquareRoot> liftAlgebraicSquareRoot(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency,
    std::uint32_t prime,
    const BigInteger& coefficientBound) {
    if (prime < 3 || prime % 2 == 0) throw std::invalid_argument("p-adic square-root lifting requires an odd prime");
    if (coefficientBound.isNegative()) throw std::invalid_argument("coefficient bound must be non-negative");

    const BigInteger bigPrime(std::to_string(prime));
    const BigInteger twiceBound = coefficientBound * BigInteger("2");
    BigInteger modulus = bigPrime;
    while (!(twiceBound < modulus)) modulus = modulus * bigPrime;

    const PadicRing finalRing(polynomials.algebraic, modulus);
    std::vector<std::uint32_t> fieldPolynomial;
    fieldPolynomial.reserve(finalRing.modulusPolynomial().size());
    for (const BigInteger& coefficient : finalRing.modulusPolynomial()) {
        fieldPolynomial.push_back(static_cast<std::uint32_t>(coefficient.moduloUnsigned(prime)));
    }
    FiniteField field(prime, std::move(fieldPolynomial));

    const auto target = algebraicTarget(polynomials, relations, dependency, finalRing);
    std::vector<std::uint32_t> targetCoefficients;
    targetCoefficients.reserve(target.size());
    for (const BigInteger& coefficient : target) {
        targetCoefficients.push_back(static_cast<std::uint32_t>(coefficient.moduloUnsigned(prime)));
    }
    const auto initialRoot = field.squareRoot(field.element(std::move(targetCoefficients)));
    if (!initialRoot.has_value()) return std::nullopt;

    std::vector<BigInteger> root;
    root.reserve(initialRoot->size());
    for (std::uint32_t coefficient : *initialRoot) root.emplace_back(std::to_string(coefficient));

    const auto twiceRoot = field.add(*initialRoot, *initialRoot);
    const auto inverseDerivative = field.inverse(twiceRoot);
    BigInteger liftedModulus = bigPrime;
    while (liftedModulus < modulus) {
        const BigInteger oldModulus = liftedModulus;
        liftedModulus = liftedModulus * bigPrime;
        const PadicRing ring(polynomials.algebraic, liftedModulus);
        std::vector<BigInteger> liftedTarget;
        liftedTarget.reserve(target.size());
        for (const BigInteger& coefficient : target) {
            liftedTarget.push_back(coefficient.modulo(liftedModulus));
        }
        const auto rootSquared = ring.multiply(root, root);
        const auto residual = ring.subtract(liftedTarget, rootSquared);

        std::vector<std::uint32_t> errorCoefficients;
        errorCoefficients.reserve(residual.size());
        for (const BigInteger& coefficient : residual) {
            auto [quotient, remainder] = coefficient.divideAndRemainder(oldModulus);
            if (!remainder.isZero()) throw std::logic_error("p-adic square-root lift lost its previous precision");
            errorCoefficients.push_back(static_cast<std::uint32_t>(quotient.moduloUnsigned(prime)));
        }
        const auto correction = field.multiply(field.element(std::move(errorCoefficients)), inverseDerivative);
        for (std::size_t i = 0; i < root.size(); ++i) {
            root[i] = (root[i] + oldModulus * BigInteger(std::to_string(correction[i]))).modulo(liftedModulus);
        }
    }

    return PadicSquareRoot{prime, std::move(modulus), coefficientBound, std::move(root)};
}

ReconstructedAlgebraicSquareRoot reconstructAlgebraicSquareRoot(
    const PolynomialPair& polynomials,
    const std::vector<Relation>& relations,
    const RelationDependency& dependency,
    const PadicSquareRoot& lifted,
    const BigInteger& n) {
    if (n.isNegative() || n.isZero() || n == BigInteger("1")) {
        throw std::invalid_argument("modulus must be greater than one");
    }
    if (lifted.modulus.isZero() || lifted.modulus.isNegative() ||
        lifted.coefficientBound.isNegative() ||
        !(lifted.coefficientBound * BigInteger("2") < lifted.modulus)) {
        throw std::invalid_argument("lift precision is insufficient for centered reconstruction");
    }
    if (lifted.coefficients.size() != polynomials.algebraic.degree()) {
        throw std::invalid_argument("lifted coefficient count does not match polynomial degree");
    }

    const BigInteger twiceBound = lifted.coefficientBound * BigInteger("2");
    std::vector<BigInteger> coefficients;
    coefficients.reserve(lifted.coefficients.size());
    for (const BigInteger& residue : lifted.coefficients) {
        if (residue.isNegative() || !(residue < lifted.modulus)) {
            throw std::invalid_argument("lifted coefficient is not a canonical residue");
        }
        BigInteger centered = residue;
        if (lifted.modulus < residue * BigInteger("2")) centered = centered - lifted.modulus;
        if (lifted.coefficientBound < absolute(centered)) {
            throw std::logic_error("centered coefficient exceeds its proven bound");
        }
        coefficients.push_back(std::move(centered));
    }

    BigInteger valueAtRoot;
    for (auto coefficient = coefficients.rbegin(); coefficient != coefficients.rend(); ++coefficient) {
        valueAtRoot = (valueAtRoot * polynomials.root + *coefficient).modulo(n);
    }

    const BigInteger leading = polynomials.algebraic.coefficients().back();
    const BigInteger correctionAtRoot = leading *
        polynomials.algebraic.evaluateDerivative(polynomials.root);
    BigInteger targetAtRoot = correctionAtRoot * correctionAtRoot;
    for (std::size_t index : dependency.relationIndices) {
        if (index >= relations.size()) throw std::out_of_range("dependency relation index");
        const Relation& relation = relations[index];
        const BigInteger linear = BigInteger(std::to_string(relation.a)) -
            BigInteger(std::to_string(relation.b)) * polynomials.root;
        targetAtRoot = (targetAtRoot * linear).modulo(n);
    }
    if (!((valueAtRoot * valueAtRoot).modulo(n) == targetAtRoot.modulo(n))) {
        throw std::logic_error("reconstructed algebraic square root failed its modulo-n check");
    }
    return {std::move(coefficients), std::move(valueAtRoot)};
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
