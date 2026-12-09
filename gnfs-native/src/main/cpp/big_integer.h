#pragma once

#include <gmp.h>

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <utility>

namespace gnfs {

class BigInteger final {
public:
    BigInteger();
    explicit BigInteger(std::string_view decimal);
    BigInteger(const BigInteger& other);
    BigInteger(BigInteger&& other) noexcept;
    ~BigInteger();

    BigInteger& operator=(const BigInteger& other);
    BigInteger& operator=(BigInteger&& other) noexcept;

    [[nodiscard]] std::string toString() const;
    [[nodiscard]] double logAbsoluteValue() const noexcept;
    [[nodiscard]] std::size_t bitLength() const noexcept;
    [[nodiscard]] bool isZero() const noexcept;
    [[nodiscard]] bool isNegative() const noexcept;
    [[nodiscard]] bool isEven() const noexcept;
    [[nodiscard]] bool isProbablePrime(int repetitions = 25) const;
    [[nodiscard]] unsigned long moduloUnsigned(unsigned long modulus) const;

    [[nodiscard]] BigInteger absoluteValue() const;
    [[nodiscard]] BigInteger squareRootFloor() const;
    [[nodiscard]] BigInteger nthRootFloor(unsigned int exponent) const;
    [[nodiscard]] BigInteger modulo(const BigInteger& modulus) const;
    [[nodiscard]] BigInteger inverseModulo(const BigInteger& modulus) const;
    [[nodiscard]] BigInteger divideExact(const BigInteger& divisor) const;
    [[nodiscard]] std::pair<BigInteger, BigInteger> divideAndRemainder(
        const BigInteger& divisor) const;

    [[nodiscard]] static BigInteger gcd(const BigInteger& lhs, const BigInteger& rhs);
    [[nodiscard]] static BigInteger powerMod(
        const BigInteger& base,
        const BigInteger& exponent,
        const BigInteger& modulus);

    friend BigInteger operator+(const BigInteger& lhs, const BigInteger& rhs);
    friend BigInteger operator-(const BigInteger& lhs, const BigInteger& rhs);
    friend BigInteger operator*(const BigInteger& lhs, const BigInteger& rhs);
    friend bool operator==(const BigInteger& lhs, const BigInteger& rhs) noexcept;
    friend bool operator<(const BigInteger& lhs, const BigInteger& rhs) noexcept;

private:
    mpz_t value_;
};

}  // namespace gnfs
