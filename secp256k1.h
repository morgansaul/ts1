#ifndef SECP256K1_H
#define SECP256K1_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

// secp256k1 field prime p = 2^256 - 2^32 - 2^9 - 2^8 - 2^7 - 2^6 - 2^4 - 1
// Represented as 4 x 64-bit little-endian limbs
typedef struct {
    uint64_t d[4];
} secp256k1_fe;

// secp256k1 scalar (for order n)
typedef struct {
    uint64_t d[4];
} secp256k1_scalar;

// secp256k1 point (affine coordinates)
typedef struct {
    secp256k1_fe x; // X coordinate
    secp256k1_fe y; // Y coordinate
} secp256k1_ge;

// secp256k1 point in Jacobian coordinates
typedef struct {
    secp256k1_fe x;
    secp256k1_fe y;
    secp256k1_fe z;
} secp256k1_gej;

// Global constants
extern const secp256k1_fe secp256k1_fe_zero;
extern const secp256k1_fe secp256k1_fe_one;
extern const secp256k1_fe secp256k1_fe_p;
extern const secp256k1_ge secp256k1_ge_g; // Generator point
extern const secp256k1_scalar secp256k1_scalar_zero;
extern const secp256k1_scalar secp256k1_scalar_one;

// Field element operations
int secp256k1_fe_equal(const secp256k1_fe *a, const secp256k1_fe *b);
void secp256k1_fe_copy(secp256k1_fe *r, const secp256k1_fe *a);
void secp256k1_fe_set_int(secp256k1_fe *r, int a);
void secp256k1_fe_from_bytes(secp256k1_fe *r, const unsigned char *a);
void secp256k1_fe_to_bytes(unsigned char *a, const secp256k1_fe *r);
void secp256k1_fe_add(secp256k1_fe *r, const secp256k1_fe *a);
void secp256k1_fe_mul_int(secp256k1_fe *r, int v);
void secp256k1_fe_sub(secp256k1_fe *r, const secp256k1_fe *a);
void secp256k1_fe_neg(secp256k1_fe *r, const secp256k1_fe *a);
void secp256k1_fe_mul(secp256k1_fe *r, const secp256k1_fe *a, const secp256k1_fe *b);
void secp256k1_fe_sqr(secp256k1_fe *r, const secp256k1_fe *a);
void secp256k1_fe_inv(secp256k1_fe *r, const secp256k1_fe *a);
void secp256k1_fe_normalize(secp256k1_fe *r);

// Point operations
void secp256k1_ge_set_infinity(secp256k1_ge *r);
void secp256k1_gej_set_infinity(secp256k1_gej *r);
int secp256k1_ge_is_infinity(const secp256k1_ge *a);
int secp256k1_gej_is_infinity(const secp256k1_gej *a);
void secp256k1_gej_add(secp256k1_gej *r, const secp256k1_gej *a, const secp256k1_gej *b);
void secp256k1_gej_add_ge(secp256k1_gej *r, const secp256k1_gej *a, const secp256k1_ge *b);
void secp256k1_gej_double(secp256k1_gej *r, const secp256k1_gej *a);
void secp256k1_ge_set_gej(secp256k1_ge *r, const secp256k1_gej *a);
void secp256k1_gej_neg(secp256k1_gej *r, const secp256k1_gej *a);
int secp256k1_gej_eq(secp256k1_gej *a, secp256k1_gej *b);
void secp256k1_ge_from_bytes(secp256k1_ge *r, const unsigned char *a);
void secp256k1_ge_to_bytes(unsigned char *a, const secp256k1_ge *r);

// Scalar operations
void secp256k1_scalar_copy(secp256k1_scalar *r, const secp256k1_scalar *a);
void secp256k1_scalar_set_int(secp256k1_scalar *r, unsigned int v);
void secp256k1_scalar_add(secp256k1_scalar *r, const secp256k1_scalar *a);
void secp256k1_scalar_mul(secp256k1_scalar *r, const secp256k1_scalar *a, const secp256k1_scalar *b);
void secp256k1_scalar_invert(secp256k1_scalar *r, const secp256k1_scalar *a);
void secp256k1_scalar_mod_mul_order(secp256k1_scalar *r);
void secp256k1_scalar_from_bytes(secp256k1_scalar *r, const unsigned char *a);
void secp256k1_scalar_to_bytes(unsigned char *a, const secp256k1_scalar *r);
void secp256k1_scalar_get_bits(const secp256k1_scalar *a, int offset, int count);
int secp256k1_scalar_eq(const secp256k1_scalar *a, const secp256k1_scalar *b);

// Scalar multiplication
void secp256k1_scalar_multiply_point(secp256k1_gej *r, const secp256k1_scalar *s, const secp256k1_ge *g);

#ifdef __cplusplus
}
#endif
#endif /* SECP256K1_H */
