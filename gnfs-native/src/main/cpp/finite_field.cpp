#include "finite_field.h"

#include <algorithm>
#include <stdexcept>
#include <string>

namespace gnfs {
namespace {

using Poly = std::vector<std::uint32_t>;

Poly trim(Poly value) {
    while (value.size() > 1 && value.back() == 0) value.pop_back();
    return value;
}

Poly multiplyMod(const Poly& lhs, const Poly& rhs, const Poly& modulus, std::uint32_t p) {
    const std::size_t d = modulus.size() - 1;
    std::vector<std::uint64_t> product(lhs.size() + rhs.size() - 1, 0);
    for (std::size_t i = 0; i < lhs.size(); ++i) {
        for (std::size_t j = 0; j < rhs.size(); ++j) {
            product[i + j] = (product[i + j] +
                static_cast<std::uint64_t>(lhs[i]) * rhs[j]) % p;
        }
    }
    for (std::size_t k = product.size(); k-- > d;) {
        const std::uint32_t lead = static_cast<std::uint32_t>(product[k]);
        for (std::size_t j = 0; j < d; ++j) {
            const std::uint64_t subtract = static_cast<std::uint64_t>(lead) * modulus[j] % p;
            product[k - d + j] = (product[k - d + j] + p - subtract) % p;
        }
    }
    product.resize(d);
    Poly result(d);
    for (std::size_t i = 0; i < d; ++i) result[i] = static_cast<std::uint32_t>(product[i]);
    return result;
}

Poly powerMod(Poly base, std::uint32_t exponent, const Poly& modulus, std::uint32_t p) {
    Poly result{1};
    while (exponent != 0) {
        if ((exponent & 1U) != 0) result = multiplyMod(result, base, modulus, p);
        exponent >>= 1U;
        if (exponent != 0) base = multiplyMod(base, base, modulus, p);
    }
    return result;
}

Poly subtractPoly(Poly lhs, const Poly& rhs, std::uint32_t p) {
    lhs.resize(std::max(lhs.size(), rhs.size()), 0);
    for (std::size_t i = 0; i < rhs.size(); ++i) {
        lhs[i] = static_cast<std::uint32_t>((static_cast<std::uint64_t>(lhs[i]) + p - rhs[i]) % p);
    }
    return trim(std::move(lhs));
}

std::uint32_t inverseMod(std::uint32_t value, std::uint32_t p) {
    std::int64_t t = 0, nextT = 1;
    std::int64_t r = p, nextR = value;
    while (nextR != 0) {
        const std::int64_t q = r / nextR;
        const auto oldT = t;
        t = nextT;
        nextT = oldT - q * nextT;
        const auto oldR = r;
        r = nextR;
        nextR = oldR - q * nextR;
    }
    if (r != 1) throw std::domain_error("non-invertible field coefficient");
    return static_cast<std::uint32_t>((t % p + p) % p);
}

Poly remainder(Poly dividend, const Poly& divisor, std::uint32_t p) {
    dividend = trim(std::move(dividend));
    const auto invLead = inverseMod(divisor.back(), p);
    while (!(dividend.size() == 1 && dividend[0] == 0) && dividend.size() >= divisor.size()) {
        const std::size_t shift = dividend.size() - divisor.size();
        const std::uint32_t factor = static_cast<std::uint32_t>(
            static_cast<std::uint64_t>(dividend.back()) * invLead % p);
        for (std::size_t i = 0; i < divisor.size(); ++i) {
            const auto amount = static_cast<std::uint64_t>(factor) * divisor[i] % p;
            dividend[shift + i] = static_cast<std::uint32_t>((dividend[shift + i] + p - amount) % p);
        }
        dividend = trim(std::move(dividend));
    }
    return dividend;
}

Poly gcd(Poly lhs, Poly rhs, std::uint32_t p) {
    while (!(rhs.size() == 1 && rhs[0] == 0)) {
        Poly rem = remainder(std::move(lhs), rhs, p);
        lhs = std::move(rhs);
        rhs = std::move(rem);
    }
    const std::uint32_t scale = inverseMod(lhs.back(), p);
    for (auto& coefficient : lhs) {
        coefficient = static_cast<std::uint32_t>(static_cast<std::uint64_t>(coefficient) * scale % p);
    }
    return trim(std::move(lhs));
}

bool isPrime(std::uint32_t value) {
    if (value < 2) return false;
    if ((value & 1U) == 0) return value == 2;
    for (std::uint32_t divisor = 3; static_cast<std::uint64_t>(divisor) * divisor <= value; divisor += 2) {
        if (value % divisor == 0) return false;
    }
    return true;
}

bool irreducible(const Poly& f, std::uint32_t p) {
    const std::size_t d = f.size() - 1;
    if (d == 0) return false;
    Poly x{0, 1};
    if (d == 1) return true;
    x.resize(d, 0);
    std::vector<std::size_t> primeDivisors;
    std::size_t remaining = d;
    for (std::size_t q = 2; q * q <= remaining; ++q) {
        if (remaining % q == 0) {
            primeDivisors.push_back(q);
            while (remaining % q == 0) remaining /= q;
        }
    }
    if (remaining > 1) primeDivisors.push_back(remaining);

    Poly frobenius = x;
    for (std::size_t i = 1; i <= d; ++i) {
        frobenius = powerMod(frobenius, p, f, p);
        if (i <= d / 2 && d % i == 0 &&
            std::find(primeDivisors.begin(), primeDivisors.end(), d / i) != primeDivisors.end()) {
            if (gcd(subtractPoly(frobenius, x, p), f, p).size() != 1) return false;
        }
    }
    return frobenius == x;
}

}  // namespace

FiniteField::FiniteField(std::uint32_t prime, std::vector<std::uint32_t> modulus)
    : prime_(prime), modulus_(std::move(modulus)) {
    if (!isPrime(prime_)) throw std::invalid_argument("characteristic must be prime");
    if (modulus_.size() < 2) throw std::invalid_argument("modulus polynomial must have positive degree");
    for (auto& coefficient : modulus_) coefficient %= prime_;
    if (modulus_.back() != 1) throw std::invalid_argument("modulus polynomial must be monic");
    if (!irreducible(modulus_, prime_)) throw std::invalid_argument("modulus polynomial must be irreducible");
}

std::uint32_t FiniteField::characteristic() const noexcept { return prime_; }
unsigned int FiniteField::degree() const noexcept { return static_cast<unsigned int>(modulus_.size() - 1); }

FiniteField::Element FiniteField::element(std::vector<std::uint32_t> coefficients) const {
    std::vector<std::uint64_t> reduced;
    reduced.reserve(coefficients.size());
    for (std::uint32_t coefficient : coefficients) reduced.push_back(coefficient % prime_);
    return reduce(std::move(reduced));
}

FiniteField::Element FiniteField::zero() const { return Element(degree(), 0); }
FiniteField::Element FiniteField::one() const { Element result = zero(); result[0] = 1; return result; }

void FiniteField::validate(const Element& value) const {
    if (value.size() != degree() ||
        std::any_of(value.begin(), value.end(), [this](std::uint32_t c) { return c >= prime_; })) {
        throw std::invalid_argument("field element is not in canonical form");
    }
}

FiniteField::Element FiniteField::add(const Element& lhs, const Element& rhs) const {
    validate(lhs);
    validate(rhs);
    Element result(degree());
    for (std::size_t i = 0; i < result.size(); ++i) result[i] = static_cast<std::uint32_t>((static_cast<std::uint64_t>(lhs[i]) + rhs[i]) % prime_);
    return result;
}

FiniteField::Element FiniteField::subtract(const Element& lhs, const Element& rhs) const {
    validate(lhs);
    validate(rhs);
    Element result(degree());
    for (std::size_t i = 0; i < result.size(); ++i) {
        result[i] = static_cast<std::uint32_t>((static_cast<std::uint64_t>(lhs[i]) + prime_ - rhs[i]) % prime_);
    }
    return result;
}

FiniteField::Element FiniteField::multiply(const Element& lhs, const Element& rhs) const {
    validate(lhs);
    validate(rhs);
    std::vector<std::uint64_t> product(2 * degree() - 1, 0);
    for (std::size_t i = 0; i < degree(); ++i) {
        for (std::size_t j = 0; j < degree(); ++j) {
            product[i + j] = (product[i + j] + static_cast<std::uint64_t>(lhs[i]) * rhs[j]) % prime_;
        }
    }
    return reduce(std::move(product));
}

FiniteField::Element FiniteField::power(const Element& value, const BigInteger& exponent) const {
    validate(value);
    if (exponent.isNegative()) throw std::invalid_argument("invalid field power");
    Element result = one(), base = value;
    BigInteger remaining = exponent;
    const BigInteger two("2");
    while (!remaining.isZero()) {
        if (remaining.moduloUnsigned(2) != 0) result = multiply(result, base);
        remaining = remaining.divideAndRemainder(two).first;
        if (!remaining.isZero()) base = multiply(base, base);
    }
    return result;
}

FiniteField::Element FiniteField::inverse(const Element& value) const {
    validate(value);
    if (std::all_of(value.begin(), value.end(), [](std::uint32_t c) { return c == 0; })) {
        throw std::domain_error("zero has no multiplicative inverse");
    }
    BigInteger cardinality("1");
    for (unsigned int i = 0; i < degree(); ++i) cardinality = cardinality * BigInteger(std::to_string(prime_));
    return power(value, cardinality - BigInteger("2"));
}

std::optional<FiniteField::Element> FiniteField::squareRoot(const Element& value) const {
    validate(value);
    const Element zeroElement = zero();
    if (value == zeroElement) return zeroElement;

    BigInteger cardinality("1");
    for (unsigned int i = 0; i < degree(); ++i) {
        cardinality = cardinality * BigInteger(std::to_string(prime_));
    }

    if (prime_ == 2) {
        BigInteger exponent("1");
        for (unsigned int i = 1; i < degree(); ++i) exponent = exponent * BigInteger("2");
        Element root = power(value, exponent);
        if (multiply(root, root) != value) throw std::logic_error("finite-field square root verification failed");
        return root;
    }

    const BigInteger oneInteger("1");
    BigInteger oddPart = cardinality - oneInteger;
    unsigned int twoAdicOrder = 0;
    const BigInteger two("2");
    while (oddPart.isEven()) {
        oddPart = oddPart.divideAndRemainder(two).first;
        ++twoAdicOrder;
    }

    const Element oneElement = one();
    Element minusOne = zeroElement;
    minusOne[0] = prime_ - 1;
    BigInteger qMinusOne = cardinality - oneInteger;
    const BigInteger eulerExponent = qMinusOne.divideAndRemainder(two).first;
    const Element symbol = power(value, eulerExponent);
    if (symbol == minusOne) return std::nullopt;
    if (symbol != oneElement) throw std::logic_error("invalid Euler criterion result in finite field");

    Element nonResidue = zeroElement;
    bool found = false;
    while (!found) {
        std::size_t i = 0;
        for (; i < nonResidue.size(); ++i) {
            if (++nonResidue[i] < prime_) break;
            nonResidue[i] = 0;
        }
        if (i == nonResidue.size()) throw std::logic_error("finite-field nonsquare search exhausted");
        if (nonResidue != zeroElement && power(nonResidue, eulerExponent) == minusOne) found = true;
    }

    Element c = power(nonResidue, oddPart);
    Element root = power(value, (oddPart + oneInteger).divideAndRemainder(two).first);
    Element t = power(value, oddPart);
    unsigned int m = twoAdicOrder;
    while (t != oneElement) {
        Element probe = t;
        unsigned int i = 0;
        for (i = 1; i < m; ++i) {
            probe = multiply(probe, probe);
            if (probe == oneElement) break;
        }
        if (i == m) throw std::logic_error("Tonelli-Shanks invariant failed");

        BigInteger exponent("1");
        for (unsigned int j = 0; j < m - i - 1; ++j) exponent = exponent * two;
        Element b = power(c, exponent);
        Element bSquared = multiply(b, b);
        root = multiply(root, b);
        t = multiply(t, bSquared);
        c = std::move(bSquared);
        m = i;
    }

    if (multiply(root, root) != value) throw std::logic_error("finite-field square root verification failed");
    return root;
}

FiniteField::Element FiniteField::reduce(std::vector<std::uint64_t> coefficients) const {
    const std::size_t d = degree();
    for (std::size_t k = coefficients.size(); k-- > d;) {
        const std::uint32_t lead = static_cast<std::uint32_t>(coefficients[k] % prime_);
        for (std::size_t j = 0; j < d; ++j) {
            const auto amount = static_cast<std::uint64_t>(lead) * modulus_[j] % prime_;
            coefficients[k - d + j] = (coefficients[k - d + j] + prime_ - amount) % prime_;
        }
    }
    Element result(d, 0);
    for (std::size_t i = 0; i < std::min(d, coefficients.size()); ++i) result[i] = static_cast<std::uint32_t>(coefficients[i] % prime_);
    return result;
}

}  // namespace gnfs
