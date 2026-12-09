#include "square_root.h"

#include <stdexcept>

namespace gnfs {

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
