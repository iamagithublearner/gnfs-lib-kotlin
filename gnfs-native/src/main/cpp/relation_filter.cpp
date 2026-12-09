#include "relation_sieve.h"

#include <algorithm>
#include <deque>
#include <limits>
#include <map>
#include <set>
#include <tuple>
#include <utility>

namespace gnfs {
namespace {

enum class ColumnKind : std::uint8_t {
    rationalPrime,
    algebraicPrime,
    rationalSign,
    algebraicSign,
};

struct ColumnKey final {
    ColumnKind kind;
    std::uint32_t prime;
    std::uint32_t root;

    bool operator<(const ColumnKey& other) const noexcept {
        return std::tie(kind, prime, root) < std::tie(other.kind, other.prime, other.root);
    }
};

std::vector<ColumnKey> oddColumns(const Relation& relation) {
    std::vector<ColumnKey> columns;
    for (const RelationFactor& factor : relation.rationalFactors) {
        if ((factor.exponent & 1U) != 0) {
            columns.push_back({ColumnKind::rationalPrime, factor.prime, factor.root});
        }
    }
    for (const RelationFactor& factor : relation.algebraicFactors) {
        if ((factor.exponent & 1U) != 0) {
            columns.push_back({ColumnKind::algebraicPrime, factor.prime, factor.root});
        }
    }
    if (relation.rationalNegative) columns.push_back({ColumnKind::rationalSign, 0, 0});
    if (relation.algebraicNegative) columns.push_back({ColumnKind::algebraicSign, 0, 0});
    std::sort(columns.begin(), columns.end());
    columns.erase(std::unique(columns.begin(), columns.end(), [](const auto& lhs, const auto& rhs) {
        return !(lhs < rhs) && !(rhs < lhs);
    }), columns.end());
    return columns;
}

}  // namespace

FilteredRelationMatrix filterSingletonColumns(const std::vector<Relation>& relations) {
    std::vector<std::vector<ColumnKey>> keysByRow;
    keysByRow.reserve(relations.size());
    std::set<ColumnKey> allKeys;
    for (const Relation& relation : relations) {
        keysByRow.push_back(oddColumns(relation));
        allKeys.insert(keysByRow.back().begin(), keysByRow.back().end());
    }

    std::map<ColumnKey, std::uint32_t> ids;
    for (const ColumnKey& key : allKeys) {
        ids.emplace(key, static_cast<std::uint32_t>(ids.size()));
    }

    std::vector<std::vector<std::uint32_t>> rows(relations.size());
    std::vector<std::vector<std::size_t>> incidence(ids.size());
    for (std::size_t row = 0; row < keysByRow.size(); ++row) {
        for (const ColumnKey& key : keysByRow[row]) {
            const std::uint32_t column = ids.at(key);
            rows[row].push_back(column);
            incidence[column].push_back(row);
        }
    }

    std::vector<std::size_t> counts;
    counts.reserve(incidence.size());
    std::deque<std::uint32_t> singletons;
    for (std::uint32_t column = 0; column < incidence.size(); ++column) {
        counts.push_back(incidence[column].size());
        if (counts.back() == 1) singletons.push_back(column);
    }

    std::vector<bool> active(relations.size(), true);
    std::size_t removed = 0;
    while (!singletons.empty()) {
        const std::uint32_t column = singletons.front();
        singletons.pop_front();
        if (counts[column] != 1) continue;

        std::size_t singletonRow = relations.size();
        for (const std::size_t row : incidence[column]) {
            if (active[row]) {
                singletonRow = row;
                break;
            }
        }
        if (singletonRow == relations.size()) continue;

        active[singletonRow] = false;
        ++removed;
        for (const std::uint32_t affected : rows[singletonRow]) {
            if (counts[affected] == 0) continue;
            --counts[affected];
            if (counts[affected] == 1) singletons.push_back(affected);
        }
    }

    const std::uint32_t noColumn = std::numeric_limits<std::uint32_t>::max();
    std::vector<std::uint32_t> remap(counts.size(), noColumn);
    std::size_t columnCount = 0;
    for (std::size_t column = 0; column < counts.size(); ++column) {
        if (counts[column] > 1) remap[column] = static_cast<std::uint32_t>(columnCount++);
    }

    FilteredRelationMatrix result{{}, {}, {}, columnCount, removed};
    for (std::size_t row = 0; row < relations.size(); ++row) {
        if (!active[row]) continue;
        std::vector<std::uint32_t> compactRow;
        compactRow.reserve(rows[row].size());
        for (const std::uint32_t column : rows[row]) {
            if (remap[column] != noColumn) compactRow.push_back(remap[column]);
        }
        result.relations.push_back(relations[row]);
        result.sourceIndices.push_back(row);
        result.rows.push_back(std::move(compactRow));
    }
    return result;
}

}  // namespace gnfs
