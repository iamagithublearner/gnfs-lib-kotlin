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
    std::uint32_t largePrimeBound = 0;
};

struct FilteredRelationMatrix final {
    std::vector<Relation> relations;
    std::vector<std::size_t> sourceIndices;
    std::vector<std::vector<std::uint32_t>> rows;
    std::size_t columnCount;
    std::size_t removedRelationCount;
};

struct RelationDependency final {
    // Indices into FilteredRelationMatrix::relations and ::rows.
    std::vector<std::size_t> relationIndices;
};

struct LinearAlgebraOptions final {
    std::size_t maxRows = 4096;
    std::size_t maxColumns = 16384;
    std::size_t maxStoredEntries = 4'000'000;
};

[[nodiscard]] std::vector<Relation> collectRelations(
    const PolynomialPair& polynomials,
    const FactorBases& factorBases,
    const RelationSieveOptions& options = {});

[[nodiscard]] FilteredRelationMatrix filterSingletonColumns(
    const std::vector<Relation>& relations);

[[nodiscard]] std::vector<RelationDependency> findDependencies(
    const FilteredRelationMatrix& matrix,
    const LinearAlgebraOptions& options = {});

}  // namespace gnfs
