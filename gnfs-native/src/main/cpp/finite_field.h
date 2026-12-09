#pragma once

#include "big_integer.h"

#include <cstdint>
#include <optional>
#include <vector>

namespace gnfs {

// F_p[x] / (modulus), where modulus is monic and irreducible.
class FiniteField final {
public:
    using Element = std::vector<std::uint32_t>;

    FiniteField(std::uint32_t prime, std::vector<std::uint32_t> modulus);

    [[nodiscard]] std::uint32_t characteristic() const noexcept;
    [[nodiscard]] unsigned int degree() const noexcept;
    [[nodiscard]] Element element(std::vector<std::uint32_t> coefficients) const;
    [[nodiscard]] Element zero() const;
    [[nodiscard]] Element one() const;
    [[nodiscard]] Element add(const Element& lhs, const Element& rhs) const;
    [[nodiscard]] Element subtract(const Element& lhs, const Element& rhs) const;
    [[nodiscard]] Element multiply(const Element& lhs, const Element& rhs) const;
    [[nodiscard]] Element power(const Element& value, const BigInteger& exponent) const;
    [[nodiscard]] Element inverse(const Element& value) const;
    [[nodiscard]] std::optional<Element> squareRoot(const Element& value) const;

private:
    std::uint32_t prime_;
    std::vector<std::uint32_t> modulus_;

    void validate(const Element& value) const;
    [[nodiscard]] Element reduce(std::vector<std::uint64_t> coefficients) const;
};

}  // namespace gnfs
