#include "relation_sieve.h"

#include <algorithm>
#include <iterator>
#include <optional>
#include <stdexcept>
#include <utility>

namespace gnfs {
namespace {

template <typename T>
std::vector<T> xorSorted(const std::vector<T>& lhs, const std::vector<T>& rhs) {
    std::vector<T> result;
    result.reserve(lhs.size() + rhs.size());
    std::set_symmetric_difference(
        lhs.begin(), lhs.end(), rhs.begin(), rhs.end(), std::back_inserter(result));
    return result;
}

struct BasisRow final {
    std::vector<std::uint32_t> columns;
    std::vector<std::size_t> relationIndices;
};

}  // namespace

std::vector<RelationDependency> findDependencies(
    const FilteredRelationMatrix& matrix,
    const LinearAlgebraOptions& options) {
    if (options.maxRows == 0 || options.maxColumns == 0 || options.maxStoredEntries == 0) {
        throw std::invalid_argument("linear-algebra limits must be positive");
    }
    if (matrix.rows.size() > options.maxRows || matrix.columnCount > options.maxColumns) {
        throw std::invalid_argument("matrix exceeds the in-memory GF(2) solver limits");
    }

    std::vector<std::optional<BasisRow>> basis(matrix.columnCount);
    std::size_t storedEntries = 0;
    std::vector<RelationDependency> dependencies;

    for (std::size_t relation = 0; relation < matrix.rows.size(); ++relation) {
        std::vector<std::uint32_t> columns = matrix.rows[relation];
        if (!std::is_sorted(columns.begin(), columns.end()) ||
            std::adjacent_find(columns.begin(), columns.end()) != columns.end() ||
            (!columns.empty() && columns.back() >= matrix.columnCount)) {
            throw std::invalid_argument("matrix row is not a sorted set of valid columns");
        }

        std::vector<std::size_t> combination{relation};
        bool inserted = false;
        while (!columns.empty()) {
            const std::uint32_t pivot = columns.back();
            if (!basis[pivot]) {
                if (storedEntries + columns.size() + combination.size() > options.maxStoredEntries) {
                    throw std::length_error("GF(2) basis exceeds its memory limit");
                }
                storedEntries += columns.size() + combination.size();
                basis[pivot].emplace(BasisRow{std::move(columns), std::move(combination)});
                inserted = true;
                break;
            }

            columns = xorSorted(columns, basis[pivot]->columns);
            combination = xorSorted(combination, basis[pivot]->relationIndices);
        }

        if (!inserted) {
            if (storedEntries + combination.size() > options.maxStoredEntries) {
                throw std::length_error("GF(2) dependencies exceed their memory limit");
            }
            storedEntries += combination.size();
            dependencies.push_back({std::move(combination)});
        }
    }

    for (const RelationDependency& dependency : dependencies) {
        std::vector<std::uint32_t> check;
        for (const std::size_t relation : dependency.relationIndices) {
            check = xorSorted(check, matrix.rows[relation]);
        }
        if (!check.empty()) throw std::logic_error("invalid GF(2) dependency");
    }
    return dependencies;
}

}  // namespace gnfs
