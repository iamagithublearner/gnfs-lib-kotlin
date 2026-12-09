#pragma once

#include "factor_base.h"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace gnfs {

struct RelationFactor final {
    std::uint32_t prime;
    std::uint32_t root;
    std::uint32_t exponent;
};

struct Relation final {
    std::int64_t a;
    std::uint32_t b;
    bool rationalNegative;
    bool algebraicNegative;
    std::vector<RelationFactor> rationalFactors;
    std::vector<RelationFactor> algebraicFactors;
};

struct RelationSieveOptions final {
    std::uint32_t aLimit = 512;
    std::uint32_t bLimit = 32;
    std::size_t relationLimit = 1000;
    double logSlack = 1.0;
};

[[nodiscard]] std::vector<Relation> collectRelations(
    const PolynomialPair& polynomials,
    const FactorBases& factorBases,
    const RelationSieveOptions& options = {});

}  // namespace gnfs
