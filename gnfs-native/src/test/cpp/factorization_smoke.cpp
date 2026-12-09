#include "factorization.h"

#include <array>
#include <cassert>
#include <iostream>
#include <string_view>

int main() {
    gnfs::FactorizationOptions options;
    options.targetDegree = 3;
    options.factorBaseBound = 300;
    options.inertPrimeSearchBound = 10'000;
    options.maxInertPrimeAttempts = 64;
    options.relationSieve.aLimit = 256;
    options.relationSieve.bLimit = 12;
    options.relationSieve.relationLimit = 1'000;

    constexpr std::array<std::string_view, 2> composites{"1022117", "1032247"};
    for (std::string_view composite : composites) {
        const gnfs::BigInteger n(composite);
        const auto factor = gnfs::findNontrivialFactor(n, options);
        assert(factor.has_value());
        assert(gnfs::BigInteger("1") < *factor);
        assert(*factor < n);
        assert(n.divideAndRemainder(*factor).second.isZero());
        std::cout << n.toString() << " = " << factor->toString()
                  << " * " << n.divideAndRemainder(*factor).first.toString() << '\n';
    }
}
