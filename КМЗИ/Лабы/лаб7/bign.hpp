#ifndef BIGN_HPP
#define BIGN_HPP

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>

/*
  Учебная реализация схемы электронной подписи Шнорра на эллиптической
  кривой с параметрами bign-curve128v1 из СТБ 34.101.45.

  Архитектура (принципы SOLID):
    - U256        — фиксированное 256-битное беззнаковое число;
    - Modulus     — арифметика по простому модулю (Монтгомери);
    - Curve       — точка и групповые операции над ней;
    - Bign        — ключи, подпись и проверка (не знает, как устроена
                    арифметика кривой, и работает через интерфейс Curve).
*/

namespace bign {

/* ------------------------------------------------------------------ */
/* 256-битное число: 8 слов по 32 бита, младшее слово первым.         */
/* ------------------------------------------------------------------ */
class U256 {
public:
    std::array<std::uint32_t, 8> w{};

    U256() = default;
    explicit U256(std::uint32_t value);

    static U256 from_hex(const std::string &hex);
    static U256 from_bytes(const std::uint8_t *data, std::size_t len);
    std::string to_hex() const;
    std::array<std::uint8_t, 32> to_bytes() const;

    bool is_zero() const;
    bool is_even() const;
    bool bit(std::size_t index) const;
    int cmp(const U256 &other) const;

    bool operator==(const U256 &other) const { return cmp(other) == 0; }
    bool operator!=(const U256 &other) const { return cmp(other) != 0; }
    bool operator<(const U256 &other) const { return cmp(other) < 0; }
    bool operator>=(const U256 &other) const { return cmp(other) >= 0; }

    void shift_left_one();
    void shift_right_one();

    static std::uint32_t add_raw(U256 &r, const U256 &a, const U256 &b);
    static std::uint32_t sub_raw(U256 &r, const U256 &a, const U256 &b);
};

/* ------------------------------------------------------------------ */
/* Арифметика по простому модулю (алгоритм Монтгомери, 32-битные слова).*/
/* ------------------------------------------------------------------ */
class Modulus {
public:
    explicit Modulus(const U256 &modulus);

    const U256 &value() const { return m_; }

    U256 add(const U256 &a, const U256 &b) const;
    U256 sub(const U256 &a, const U256 &b) const;
    U256 mul(const U256 &a, const U256 &b) const;   /* обычное произведение */
    U256 inv(const U256 &a) const;                  /* обратный по модулю */

    U256 to_mont(const U256 &a) const;
    U256 from_mont(const U256 &a) const;
    U256 one_mont() const { return one_mont_; }
    bool is_zero(const U256 &a) const { return a.is_zero(); }
    bool equal(const U256 &a, const U256 &b) const { return a == b; }

private:
    U256 m_;
    U256 r2_;          /* R^2 mod m, R = 2^256 */
    U256 one_mont_;    /* R mod m */
    std::uint32_t n0_; /* -m^{-1} mod 2^32 */

    U256 mont_mul(const U256 &a, const U256 &b) const;
    U256 double_mod(const U256 &a) const;
};

/* ------------------------------------------------------------------ */
/* Точка в проективных координатах Якоби (x : y : z), z = 0 — бесконечно.*/
/* ------------------------------------------------------------------ */
struct Point {
    U256 x;
    U256 y;
    U256 z;
    bool infinite = true;

    bool is_infinite() const { return infinite; }
};

/* ------------------------------------------------------------------ */
/* Кривая y^2 = x^3 + a*x + b над F_p, базовая точка G порядка q.     */
/* ------------------------------------------------------------------ */
class Curve {
public:
    Curve();

    const U256 &order() const { return q_; }
    const Point &base() const { return g_; }
    const Point &base_affine() const { return g_affine_; }
    const U256 &field_prime() const { return p_; }

    Point add(const Point &a, const Point &b) const;
    Point dbl(const Point &a) const;
    Point mul(const Point &a, const U256 &scalar) const;

    Point to_affine(const Point &a) const;
    Point from_affine(const Point &a) const;
    bool is_on_curve(const Point &a) const;
    bool is_valid_public(const Point &a) const;

    U256 mod_order(const U256 &a) const;
    U256 mod_add_order(const U256 &a, const U256 &b) const { return fq_.add(a, b); }
    U256 mod_mul_order(const U256 &a, const U256 &b) const { return fq_.mul(a, b); }
    U256 neg_order(const U256 &a) const { return fq_.sub(U256(0u), a); }

private:
    U256 p_;
    U256 q_;
    U256 a_;
    U256 b_;
    Point g_;
    Point g_affine_;
    Modulus fp_;
    Modulus fq_;
    U256 a_mont_;
    U256 b_mont_;

    U256 mul_small(const U256 &a, std::uint32_t k) const;
    U256 add_p(const U256 &a, const U256 &b) const { return fp_.add(a, b); }
    U256 sub_p(const U256 &a, const U256 &b) const { return fp_.sub(a, b); }
    U256 mul_p(const U256 &a, const U256 &b) const { return fp_.mul(a, b); }
};

/* ------------------------------------------------------------------ */
/* Ключи и подпись.                                                   */
/* ------------------------------------------------------------------ */
struct PrivateKey {
    U256 d;

    std::string to_hex() const { return d.to_hex(); }
    static bool from_hex(const std::string &hex, PrivateKey &key);
};

struct PublicKey {
    U256 x;
    U256 y;

    std::string to_hex() const { return x.to_hex() + "\n" + y.to_hex(); }
    static bool from_hex(const std::string &x_hex, const std::string &y_hex,
                         PublicKey &key);
};

struct Signature {
    U256 r;
    U256 s;

    std::string to_hex() const { return r.to_hex() + "\n" + s.to_hex(); }
};

/* ------------------------------------------------------------------ */
/* Схема подписи. Интерфейс не зависит от деталей арифметики кривой.  */
/* ------------------------------------------------------------------ */
class Bign {
public:
    explicit Bign(const Curve &curve) : curve_(curve) {}

    bool generate_keypair(PrivateKey &sk, PublicKey &pk) const;

    bool sign(const PrivateKey &sk, const std::uint8_t *message,
              std::size_t message_len, Signature &sig) const;

    bool verify(const PublicKey &pk, const std::uint8_t *message,
                std::size_t message_len, const Signature &sig) const;

    static void hash_message(const std::uint8_t *message, std::size_t len,
                             std::uint8_t out[32]);
    static void hash_with_point(const std::uint8_t *message, std::size_t len,
                                const Point &point, std::uint8_t out[32]);

private:
    const Curve &curve_;

    U256 random_scalar() const;
    bool public_from_private(const U256 &d, PublicKey &pk) const;
};

} // namespace bign

#endif /* BIGN_HPP */
