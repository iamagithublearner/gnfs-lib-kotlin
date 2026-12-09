#include "big_integer.h"

#include <cmath>
#include <stdexcept>

namespace gnfs {
namespace {

bool isDecimal(std::string_view value) {
    if (value.empty()) return false;

    std::size_t index = (value.front() == '+' || value.front() == '-') ? 1 : 0;
    if (index == value.size()) return false;

    for (; index < value.size(); ++index) {
        if (value[index] < '0' || value[index] > '9') return false;
    }
    return true;
}

void requirePositive(const BigInteger& value, const char* name) {
    if (value.isZero() || value.isNegative()) {
        throw std::invalid_argument(std::string(name) + " must be positive");
    }
}

}  // namespace

BigInteger::BigInteger() {
    mpz_init(value_);
}

BigInteger::BigInteger(std::string_view decimal) {
    if (!isDecimal(decimal)) {
        throw std::invalid_argument("integer must be a signed decimal string");
    }
    const std::string input(decimal);
    mpz_init(value_);
    if (mpz_set_str(value_, input.c_str(), 10) != 0) {
        mpz_clear(value_);
        throw std::invalid_argument("invalid decimal integer");
    }
}

BigInteger::BigInteger(const BigInteger& other) {
    mpz_init_set(value_, other.value_);
}

BigInteger::BigInteger(BigInteger&& other) noexcept {
    mpz_init(value_);
    mpz_swap(value_, other.value_);
}

BigInteger::~BigInteger() {
    mpz_clear(value_);
}

BigInteger& BigInteger::operator=(const BigInteger& other) {
    if (this != &other) mpz_set(value_, other.value_);
    return *this;
}

BigInteger& BigInteger::operator=(BigInteger&& other) noexcept {
    if (this != &other) mpz_swap(value_, other.value_);
    return *this;
}

std::string BigInteger::toString() const {
    std::string result(mpz_sizeinbase(value_, 10) + 2, '\0');
    mpz_get_str(result.data(), 10, value_);
    result.resize(std::char_traits<char>::length(result.c_str()));
    return result;
}

double BigInteger::logAbsoluteValue() const noexcept {
    if (isZero()) return -INFINITY;
    mp_exp_t exponent = 0;
    const double mantissa = std::fabs(mpz_get_d_2exp(&exponent, value_));
    return std::log(mantissa) + static_cast<double>(exponent) * std::log(2.0);
}

std::size_t BigInteger::bitLength() const noexcept {
    return isZero() ? 0 : mpz_sizeinbase(value_, 2);
}

bool BigInteger::isZero() const noexcept {
    return mpz_sgn(value_) == 0;
}

bool BigInteger::isNegative() const noexcept {
    return mpz_sgn(value_) < 0;
}

bool BigInteger::isEven() const noexcept {
    return mpz_even_p(value_) != 0;
}

bool BigInteger::isProbablePrime(int repetitions) const {
    if (repetitions < 1) {
        throw std::invalid_argument("primality repetitions must be positive");
    }
    return mpz_probab_prime_p(value_, repetitions) > 0;
}

unsigned long BigInteger::moduloUnsigned(unsigned long modulus) const {
    if (modulus == 0) throw std::invalid_argument("modulus must be positive");
    return mpz_fdiv_ui(value_, modulus);
}

BigInteger BigInteger::absoluteValue() const {
    BigInteger result;
    mpz_abs(result.value_, value_);
    return result;
}

BigInteger BigInteger::squareRootFloor() const {
    if (isNegative()) throw std::domain_error("square root of a negative integer");
    BigInteger result;
    mpz_sqrt(result.value_, value_);
    return result;
}

BigInteger BigInteger::nthRootFloor(unsigned int exponent) const {
    if (isNegative()) throw std::domain_error("root of a negative integer");
    if (exponent == 0) throw std::invalid_argument("root exponent must be positive");
    BigInteger result;
    mpz_root(result.value_, value_, exponent);
    return result;
}

BigInteger BigInteger::modulo(const BigInteger& modulus) const {
    requirePositive(modulus, "modulus");
    BigInteger result;
    mpz_fdiv_r(result.value_, value_, modulus.value_);
    return result;
}

BigInteger BigInteger::inverseModulo(const BigInteger& modulus) const {
    requirePositive(modulus, "modulus");
    BigInteger result;
    if (mpz_invert(result.value_, value_, modulus.value_) == 0) {
        throw std::domain_error("integer has no inverse modulo modulus");
    }
    return result;
}

BigInteger BigInteger::divideExact(const BigInteger& divisor) const {
    if (divisor.isZero()) throw std::domain_error("division by zero");
    if (mpz_divisible_p(value_, divisor.value_) == 0) {
        throw std::domain_error("integer division is not exact");
    }
    BigInteger result;
    mpz_divexact(result.value_, value_, divisor.value_);
    return result;
}

std::pair<BigInteger, BigInteger> BigInteger::divideAndRemainder(
    const BigInteger& divisor) const {
    if (divisor.isZero()) throw std::domain_error("division by zero");
    BigInteger quotient;
    BigInteger remainder;
    mpz_tdiv_qr(quotient.value_, remainder.value_, value_, divisor.value_);
    return {std::move(quotient), std::move(remainder)};
}

BigInteger BigInteger::gcd(const BigInteger& lhs, const BigInteger& rhs) {
    BigInteger result;
    mpz_gcd(result.value_, lhs.value_, rhs.value_);
    return result;
}

BigInteger BigInteger::powerMod(
    const BigInteger& base,
    const BigInteger& exponent,
    const BigInteger& modulus) {
    if (exponent.isNegative()) throw std::invalid_argument("exponent must be non-negative");
    requirePositive(modulus, "modulus");
    BigInteger result;
    mpz_powm(result.value_, base.value_, exponent.value_, modulus.value_);
    return result;
}

BigInteger operator+(const BigInteger& lhs, const BigInteger& rhs) {
    BigInteger result;
    mpz_add(result.value_, lhs.value_, rhs.value_);
    return result;
}

BigInteger operator-(const BigInteger& lhs, const BigInteger& rhs) {
    BigInteger result;
    mpz_sub(result.value_, lhs.value_, rhs.value_);
    return result;
}

BigInteger operator*(const BigInteger& lhs, const BigInteger& rhs) {
    BigInteger result;
    mpz_mul(result.value_, lhs.value_, rhs.value_);
    return result;
}

bool operator==(const BigInteger& lhs, const BigInteger& rhs) noexcept {
    return mpz_cmp(lhs.value_, rhs.value_) == 0;
}

bool operator<(const BigInteger& lhs, const BigInteger& rhs) noexcept {
    return mpz_cmp(lhs.value_, rhs.value_) < 0;
}

}  // namespace gnfs
