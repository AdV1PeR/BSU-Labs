#include "bign.hpp"
#include "belt_hash.h"

#include <algorithm>
#include <cctype>
#include <cstring>
#include <random>
#include <vector>

namespace bign {

/* ================================================================== */
/* U256                                                               */
/* ================================================================== */

U256::U256(std::uint32_t value)
{
    w.fill(0u);
    w[0] = value;
}

U256 U256::from_bytes(const std::uint8_t *data, std::size_t len)
{
    U256 r;
    r.w.fill(0u);
    if (data == nullptr) {
        return r;
    }
    if (len > 32u) {
        data += (len - 32u);
        len = 32u;
    }
    for (std::size_t i = 0u; i < len; ++i) {
        std::size_t pos = len - 1u - i; /* позиция байта от младшего */
        r.w[pos / 4u] |= static_cast<std::uint32_t>(data[i]) << (8u * (pos % 4u));
    }
    return r;
}

U256 U256::from_hex(const std::string &hex)
{
    std::vector<std::uint8_t> bytes;
    int high = -1;
    for (char ch : hex) {
        if (std::isxdigit(static_cast<unsigned char>(ch)) == 0) {
            continue;
        }
        int value = std::isdigit(static_cast<unsigned char>(ch)) != 0
                        ? ch - '0'
                        : (std::tolower(static_cast<unsigned char>(ch)) - 'a' + 10);
        if (high < 0) {
            high = value;
        } else {
            bytes.push_back(static_cast<std::uint8_t>((high << 4) | value));
            high = -1;
        }
    }
    return from_bytes(bytes.data(), bytes.size());
}

std::array<std::uint8_t, 32> U256::to_bytes() const
{
    std::array<std::uint8_t, 32> out{};
    for (std::size_t i = 0u; i < 32u; ++i) {
        std::size_t pos = 31u - i;
        out[i] = static_cast<std::uint8_t>(w[pos / 4u] >> (8u * (pos % 4u)));
    }
    return out;
}

std::string U256::to_hex() const
{
    static const char digits[] = "0123456789ABCDEF";
    auto bytes = to_bytes();
    std::string out;
    out.reserve(64u);
    for (std::uint8_t byte : bytes) {
        out.push_back(digits[byte >> 4u]);
        out.push_back(digits[byte & 0x0Fu]);
    }
    return out;
}

bool U256::is_zero() const
{
    return std::all_of(w.begin(), w.end(), [](std::uint32_t x) { return x == 0u; });
}

bool U256::is_even() const
{
    return (w[0] & 1u) == 0u;
}

bool U256::bit(std::size_t index) const
{
    if (index >= 256u) {
        return false;
    }
    return ((w[index / 32u] >> (index % 32u)) & 1u) != 0u;
}

int U256::cmp(const U256 &other) const
{
    for (std::size_t i = 8u; i-- > 0u;) {
        if (w[i] != other.w[i]) {
            return w[i] < other.w[i] ? -1 : 1;
        }
    }
    return 0;
}

void U256::shift_left_one()
{
    std::uint32_t carry = 0u;
    for (std::size_t i = 0u; i < 8u; ++i) {
        std::uint32_t next = w[i] >> 31u;
        w[i] = (w[i] << 1u) | carry;
        carry = next;
    }
}

void U256::shift_right_one()
{
    std::uint32_t carry = 0u;
    for (std::size_t i = 8u; i-- > 0u;) {
        std::uint32_t next = w[i] & 1u;
        w[i] = (w[i] >> 1u) | (carry << 31u);
        carry = next;
    }
}

std::uint32_t U256::add_raw(U256 &r, const U256 &a, const U256 &b)
{
    std::uint64_t carry = 0u;
    for (std::size_t i = 0u; i < 8u; ++i) {
        std::uint64_t sum = static_cast<std::uint64_t>(a.w[i]) + b.w[i] + carry;
        r.w[i] = static_cast<std::uint32_t>(sum);
        carry = sum >> 32u;
    }
    return static_cast<std::uint32_t>(carry);
}

std::uint32_t U256::sub_raw(U256 &r, const U256 &a, const U256 &b)
{
    std::uint64_t borrow = 0u;
    for (std::size_t i = 0u; i < 8u; ++i) {
        std::uint64_t ai = a.w[i];
        std::uint64_t bi = static_cast<std::uint64_t>(b.w[i]) + borrow;
        r.w[i] = static_cast<std::uint32_t>(ai - bi);
        borrow = ai < bi ? 1u : 0u;
    }
    return static_cast<std::uint32_t>(borrow);
}

/* ================================================================== */
/* Modulus                                                            */
/* ================================================================== */

Modulus::Modulus(const U256 &modulus) : m_(modulus), n0_(0u)
{
    std::uint32_t m0 = m_.w[0];
    std::uint32_t inv = 1u;
    for (int i = 0; i < 5; ++i) {
        inv *= 2u - m0 * inv;
    }
    n0_ = 0u - inv;

    U256 r(1u);
    for (int i = 0; i < 256; ++i) {
        r = double_mod(r);
    }
    one_mont_ = r;
    for (int i = 0; i < 256; ++i) {
        r = double_mod(r);
    }
    r2_ = r;
}

U256 Modulus::double_mod(const U256 &a) const
{
    bool carry = (a.w[7] & 0x80000000u) != 0u;
    U256 r = a;
    r.shift_left_one();
    if (carry) {
        U256 tmp;
        U256::sub_raw(tmp, r, m_);
        r = tmp;
    }
    return r;
}

U256 Modulus::add(const U256 &a, const U256 &b) const
{
    U256 r;
    std::uint32_t carry = U256::add_raw(r, a, b);
    if (carry != 0u || r.cmp(m_) >= 0) {
        U256 tmp;
        U256::sub_raw(tmp, r, m_);
        r = tmp;
    }
    return r;
}

U256 Modulus::sub(const U256 &a, const U256 &b) const
{
    U256 r;
    if (a.cmp(b) >= 0) {
        U256::sub_raw(r, a, b);
    } else {
        U256 tmp;
        U256::sub_raw(tmp, a, b); /* 2^256 + a - b */
        U256::add_raw(r, tmp, m_);
    }
    return r;
}

U256 Modulus::mont_mul(const U256 &a, const U256 &b) const
{
    std::uint32_t t[10] = {0u};

    for (std::size_t i = 0u; i < 8u; ++i) {
        std::uint64_t carry = 0u;
        for (std::size_t j = 0u; j < 8u; ++j) {
            std::uint64_t uv = static_cast<std::uint64_t>(t[j]) +
                               static_cast<std::uint64_t>(a.w[j]) * b.w[i] + carry;
            t[j] = static_cast<std::uint32_t>(uv);
            carry = uv >> 32u;
        }
        std::uint64_t uv = static_cast<std::uint64_t>(t[8]) + carry;
        t[8] = static_cast<std::uint32_t>(uv);
        t[9] = static_cast<std::uint32_t>(uv >> 32u);

        std::uint32_t mm = t[0] * n0_;
        carry = 0u;
        for (std::size_t j = 0u; j < 8u; ++j) {
            std::uint64_t uv2 = static_cast<std::uint64_t>(t[j]) +
                                static_cast<std::uint64_t>(mm) * m_.w[j] + carry;
            if (j > 0u) {
                t[j - 1u] = static_cast<std::uint32_t>(uv2);
            }
            carry = uv2 >> 32u;
        }
        uv = static_cast<std::uint64_t>(t[8]) + carry;
        t[7] = static_cast<std::uint32_t>(uv);
        carry = uv >> 32u;
        t[8] = static_cast<std::uint32_t>(t[9] + carry);
    }

    U256 r;
    for (std::size_t i = 0u; i < 8u; ++i) {
        r.w[i] = t[i];
    }
    if (t[8] != 0u || r.cmp(m_) >= 0) {
        U256 tmp;
        U256::sub_raw(tmp, r, m_);
        r = tmp;
    }
    return r;
}

U256 Modulus::to_mont(const U256 &a) const
{
    return mont_mul(a, r2_);
}

U256 Modulus::from_mont(const U256 &a) const
{
    return mont_mul(a, U256(1u));
}

U256 Modulus::mul(const U256 &a, const U256 &b) const
{
    return from_mont(mont_mul(to_mont(a), to_mont(b)));
}

U256 Modulus::inv(const U256 &a) const
{
    U256 u = a;
    U256 v = m_;
    U256 x1(1u);
    U256 x2(0u);
    const U256 one(1u);

    while (u != one && v != one) {
        while (u.is_even()) {
            u.shift_right_one();
            if (x1.is_even()) {
                x1.shift_right_one();
            } else {
                U256 t;
                std::uint32_t carry = U256::add_raw(t, x1, m_);
                t.shift_right_one();
                if (carry != 0u) {
                    t.w[7] |= 0x80000000u;
                }
                x1 = t;
            }
        }
        while (v.is_even()) {
            v.shift_right_one();
            if (x2.is_even()) {
                x2.shift_right_one();
            } else {
                U256 t;
                std::uint32_t carry = U256::add_raw(t, x2, m_);
                t.shift_right_one();
                if (carry != 0u) {
                    t.w[7] |= 0x80000000u;
                }
                x2 = t;
            }
        }
        if (u.cmp(v) >= 0) {
            U256::sub_raw(u, u, v);
            x1 = sub(x1, x2);
        } else {
            U256::sub_raw(v, v, u);
            x2 = sub(x2, x1);
        }
    }
    return u == one ? x1 : x2;
}

/* ================================================================== */
/* Curve: параметры bign-curve128v1 (СТБ 34.101.45, приложение Б)     */
/* ================================================================== */

Curve::Curve()
    : p_(U256::from_hex("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"
                        "FFFFFFFFFFFFFFFFFFFFFFFFFFFFFF43")),
      q_(U256::from_hex("FFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF"
                        "D95C8ED60DFB4DFC7E5ABF99263D6607")),
      fp_(p_),
      fq_(q_)
{
    a_ = fp_.sub(U256(0u), U256(3u)); /* a = p - 3 */

    b_ = U256::from_hex("77CE6C1515F3A8EDD2C13AABE4D8FBBE"
                        "4CF55069978B9253B22E7D6BD69C03F1");

    U256 yg = U256::from_hex("6BF7FC3CFB16D69F5CE4C9A351D6835D"
                             "78913966C408F6521E29CF1804516A93");

    g_affine_.x = U256(0u);
    g_affine_.y = yg;
    g_affine_.z = U256(1u);
    g_affine_.infinite = false;

    g_.x = U256(0u);
    g_.y = yg;
    g_.z = U256(1u);
    g_.infinite = false;

    a_mont_ = a_;
    b_mont_ = b_;
}

U256 Curve::mul_small(const U256 &a, std::uint32_t k) const
{
    U256 r(0u);
    U256 base = a;
    std::uint32_t e = k;
    while (e != 0u) {
        if ((e & 1u) != 0u) {
            r = add_p(r, base);
        }
        base = add_p(base, base);
        e >>= 1u;
    }
    return r;
}

Point Curve::dbl(const Point &a) const
{
    if (a.is_infinite() || fp_.is_zero(a.z)) {
        return a;
    }

    U256 xx = mul_p(a.x, a.x);
    U256 yy = mul_p(a.y, a.y);
    U256 yyyy = mul_p(yy, yy);
    U256 zz = mul_p(a.z, a.z);
    U256 zz2 = mul_p(zz, zz);

    /* S = 2*((X + YY)^2 - XX - YYYY) */
    U256 t = add_p(a.x, yy);
    t = mul_p(t, t);
    t = sub_p(t, xx);
    t = sub_p(t, yyyy);
    U256 s = mul_small(t, 2u);

    /* M = 3*(XX - ZZ^2) при a = -3 */
    U256 m = sub_p(xx, zz2);
    m = mul_small(m, 3u);

    Point r;
    r.infinite = false;
    r.x = sub_p(mul_p(m, m), mul_small(s, 2u));

    U256 eight_yyyy = mul_small(yyyy, 8u);
    U256 smt = sub_p(s, r.x);
    r.y = sub_p(mul_p(m, smt), eight_yyyy);

    U256 yz = add_p(a.y, a.z);
    r.z = sub_p(sub_p(mul_p(yz, yz), yy), zz);
    return r;
}

Point Curve::add(const Point &a, const Point &b) const
{
    if (a.is_infinite()) {
        return b;
    }
    if (b.is_infinite()) {
        return a;
    }

    U256 z1z1 = mul_p(a.z, a.z);
    U256 z2z2 = mul_p(b.z, b.z);
    U256 u1 = mul_p(a.x, z2z2);
    U256 u2 = mul_p(b.x, z1z1);
    U256 s1 = mul_p(mul_p(a.y, b.z), z2z2);
    U256 s2 = mul_p(mul_p(b.y, a.z), z1z1);

    U256 h = sub_p(u2, u1);
    U256 i = mul_p(mul_small(h, 2u), mul_small(h, 2u));
    U256 j = mul_p(h, i);
    U256 rr = mul_small(sub_p(s2, s1), 2u);
    U256 v = mul_p(u1, i);

    if (fp_.is_zero(h)) {
        if (fp_.is_zero(rr)) {
            return dbl(a);
        }
        Point inf;
        inf.infinite = true;
        inf.x = U256(0u);
        inf.y = U256(0u);
        inf.z = U256(0u);
        return inf;
    }

    Point r;
    r.infinite = false;
    r.x = sub_p(sub_p(mul_p(rr, rr), j), mul_small(v, 2u));

    U256 t = sub_p(v, r.x);
    U256 two_s1_j = mul_small(mul_p(s1, j), 2u);
    r.y = sub_p(mul_p(rr, t), two_s1_j);

    U256 zz = sub_p(sub_p(mul_p(add_p(a.z, b.z), add_p(a.z, b.z)), z1z1), z2z2);
    r.z = mul_p(zz, h);
    return r;
}

Point Curve::mul(const Point &a, const U256 &scalar) const
{
    Point result;
    result.infinite = true;
    result.x = U256(0u);
    result.y = U256(0u);
    result.z = U256(0u);

    Point cur = a;
    for (std::size_t i = 0u; i < 256u; ++i) {
        if (scalar.bit(i)) {
            result = add(result, cur);
        }
        cur = dbl(cur);
    }
    return result;
}

Point Curve::to_affine(const Point &a) const
{
    if (a.is_infinite() || fp_.is_zero(a.z)) {
        Point inf;
        inf.infinite = true;
        inf.x = U256(0u);
        inf.y = U256(0u);
        inf.z = U256(0u);
        return inf;
    }
    U256 zinv = fp_.inv(a.z);
    U256 z2 = mul_p(zinv, zinv);
    U256 z3 = mul_p(z2, zinv);

    Point r;
    r.infinite = false;
    r.x = mul_p(a.x, z2);
    r.y = mul_p(a.y, z3);
    r.z = U256(1u);
    return r;
}

Point Curve::from_affine(const Point &a) const
{
    if (a.is_infinite()) {
        Point inf;
        inf.infinite = true;
        inf.x = U256(0u);
        inf.y = U256(0u);
        inf.z = U256(0u);
        return inf;
    }
    Point r;
    r.infinite = false;
    r.x = a.x;
    r.y = a.y;
    r.z = U256(1u);
    return r;
}

bool Curve::is_on_curve(const Point &a) const
{
    if (a.is_infinite()) {
        return false;
    }
    if (a.x.cmp(p_) >= 0 || a.y.cmp(p_) >= 0) {
        return false;
    }
    U256 left = fp_.mul(a.y, a.y);
    U256 right = fp_.mul(a.x, a.x);
    right = fp_.add(right, a_);
    right = fp_.mul(right, a.x);
    right = fp_.add(right, b_);
    return left == right;
}
bool Curve::is_valid_public(const Point &a) const
{
    return !a.is_infinite() && is_on_curve(a);
}

U256 Curve::mod_order(const U256 &a) const
{
    if (a.cmp(q_) >= 0) {
        return fq_.sub(a, q_);
    }
    return a;
}

/* ================================================================== */
/* Ключи                                                              */
/* ================================================================== */

bool PrivateKey::from_hex(const std::string &hex, PrivateKey &key)
{
    key.d = U256::from_hex(hex);
    return !key.d.is_zero();
}

bool PublicKey::from_hex(const std::string &x_hex, const std::string &y_hex,
                         PublicKey &key)
{
    key.x = U256::from_hex(x_hex);
    key.y = U256::from_hex(y_hex);
    return true;
}

/* ================================================================== */
/* Схема подписи                                                      */
/* ================================================================== */

void Bign::hash_message(const std::uint8_t *message, std::size_t len,
                        std::uint8_t out[32])
{
    belt_hash(message, len, out);
}

void Bign::hash_with_point(const std::uint8_t *message, std::size_t len,
                           const Point &point, std::uint8_t out[32])
{
    std::vector<std::uint8_t> buffer;
    buffer.reserve(len + 64u);
    if (message != nullptr && len > 0u) {
        buffer.insert(buffer.end(), message, message + len);
    }
    auto xb = point.x.to_bytes();
    auto yb = point.y.to_bytes();
    buffer.insert(buffer.end(), xb.begin(), xb.end());
    buffer.insert(buffer.end(), yb.begin(), yb.end());
    belt_hash(buffer.data(), buffer.size(), out);
}

U256 Bign::random_scalar() const
{
    std::random_device rd;
    std::mt19937_64 gen(static_cast<std::uint64_t>(rd()) ^
                        (static_cast<std::uint64_t>(rd()) << 32u));

    for (;;) {
        U256 r;
        for (std::size_t i = 0u; i < 4u; ++i) {
            std::uint64_t v = gen();
            r.w[2u * i] = static_cast<std::uint32_t>(v);
            r.w[2u * i + 1u] = static_cast<std::uint32_t>(v >> 32u);
        }
        if (!r.is_zero() && r.cmp(curve_.order()) < 0) {
            return r;
        }
    }
}

bool Bign::public_from_private(const U256 &d, PublicKey &pk) const
{
    Point p = curve_.to_affine(curve_.mul(curve_.base(), d));
    if (!curve_.is_valid_public(p)) {
        return false;
    }
    pk.x = p.x;
    pk.y = p.y;
    return true;
}

bool Bign::generate_keypair(PrivateKey &sk, PublicKey &pk) const
{
    for (int attempt = 0; attempt < 16; ++attempt) {
        sk.d = random_scalar();
        if (public_from_private(sk.d, pk)) {
            return true;
        }
    }
    return false;
}

bool Bign::sign(const PrivateKey &sk, const std::uint8_t *message,
                std::size_t message_len, Signature &sig) const
{
    if (sk.d.is_zero() || sk.d.cmp(curve_.order()) >= 0) {
        return false;
    }

    for (int attempt = 0; attempt < 64; ++attempt) {
        U256 k = random_scalar();
        Point r_point = curve_.to_affine(curve_.mul(curve_.base(), k));
        if (r_point.is_infinite()) {
            continue;
        }

        std::uint8_t digest[32];
        hash_with_point(message, message_len, r_point, digest);
        U256 r = curve_.mod_order(U256::from_bytes(digest, sizeof(digest)));
        if (r.is_zero()) {
            continue;
        }

        /* s = (k + d * r) mod q */
        U256 s = curve_.mod_add_order(k, curve_.mod_mul_order(sk.d, r));
        if (s.is_zero()) {
            continue;
        }

        sig.r = r;
        sig.s = s;
        return true;
    }
    return false;
}

bool Bign::verify(const PublicKey &pk, const std::uint8_t *message,
                  std::size_t message_len, const Signature &sig) const
{
    Point y;
    y.x = pk.x;
    y.y = pk.y;
    y.z = U256(1u);
    y.infinite = false;

    if (!curve_.is_valid_public(y)) {
        return false;
    }
    Point y_mont = curve_.from_affine(y);
    if (sig.r.is_zero() || sig.s.is_zero()) {
        return false;
    }
    if (sig.r.cmp(curve_.order()) >= 0 || sig.s.cmp(curve_.order()) >= 0) {
        return false;
    }

    /* R' = s*G - r*Y = s*G + (q - r)*Y */
    U256 neg_r = curve_.neg_order(sig.r);
    Point sg = curve_.mul(curve_.base(), sig.s);
    Point ry = curve_.mul(y_mont, neg_r);
    Point r_point = curve_.to_affine(curve_.add(sg, ry));
    if (r_point.is_infinite()) {
        return false;
    }

    std::uint8_t digest[32];
    hash_with_point(message, message_len, r_point, digest);
    U256 r_check = curve_.mod_order(U256::from_bytes(digest, sizeof(digest)));
    return r_check == sig.r;
}

} // namespace bign
