/*
 * rem_pio2_common.h - Internal helpers for argument reduction
 *
 * This header contains internal macros and helper functions used by
 * both the double and single precision implementations.
 */

#ifndef REM_PIO2_COMMON_H
#define REM_PIO2_COMMON_H

#include <stdint.h>
#include <math.h>

/* ========== IEEE 754 bit manipulation for double ========== */

/* Extract high 32 bits of a double */
static inline uint32_t get_high_word(double x) {
    union { double d; uint64_t u; } u;
    u.d = x;
    return (uint32_t)(u.u >> 32);
}

/* Extract low 32 bits of a double */
static inline uint32_t get_low_word(double x) {
    union { double d; uint64_t u; } u;
    u.d = x;
    return (uint32_t)u.u;
}

/* Set high 32 bits of a double */
static inline double set_high_word(double x, uint32_t hi) {
    union { double d; uint64_t u; } u;
    u.d = x;
    u.u = ((uint64_t)hi << 32) | (u.u & 0xFFFFFFFFULL);
    return u.d;
}

/* Create a double from high and low 32-bit words */
static inline double make_double(uint32_t hi, uint32_t lo) {
    union { double d; uint64_t u; } u;
    u.u = ((uint64_t)hi << 32) | lo;
    return u.d;
}

/* Get all 64 bits of a double */
static inline uint64_t double_to_bits(double x) {
    union { double d; uint64_t u; } u;
    u.d = x;
    return u.u;
}

/* Create a double from 64 bits */
static inline double bits_to_double(uint64_t bits) {
    union { double d; uint64_t u; } u;
    u.u = bits;
    return u.d;
}

/* ========== IEEE 754 bit manipulation for float ========== */

/* Get 32 bits of a float */
static inline uint32_t float_to_bits(float x) {
    union { float f; uint32_t u; } u;
    u.f = x;
    return u.u;
}

/* Create a float from 32 bits */
static inline float bits_to_float(uint32_t bits) {
    union { float f; uint32_t u; } u;
    u.u = bits;
    return u.f;
}

/* ========== Constants ========== */

/* 2^24 for scaling 24-bit chunks */
#define TWO24   16777216.0        /* 0x1p24 */
#define TWON24  5.9604644775390625e-8  /* 0x1p-24 */

/* Bit masks */
#define EXPONENT_MASK_D  0x7FF00000U   /* Exponent bits in high word of double */
#define MANTISSA_HI_MASK 0x000FFFFFU   /* High 20 bits of mantissa */
#define SIGN_MASK_D      0x80000000U   /* Sign bit */

#define EXPONENT_MASK_F  0x7F800000U   /* Exponent bits in float */
#define MANTISSA_MASK_F  0x007FFFFFU   /* 23-bit mantissa of float */
#define SIGN_MASK_F      0x80000000U   /* Sign bit */

/* ========== Helper functions ========== */

/*
 * scalbn - Scale x by 2^n (ldexp equivalent)
 * This is often faster than the library function.
 */
static inline double scalbn_fast(double x, int n) {
    union { double d; uint64_t u; } u;
    if (n > 1023) {
        x *= 0x1p1023;
        n -= 1023;
        if (n > 1023) {
            x *= 0x1p1023;
            n -= 1023;
            if (n > 1023) n = 1023;
        }
    } else if (n < -1022) {
        x *= 0x1p-1022;
        n += 1022;
        if (n < -1022) {
            x *= 0x1p-1022;
            n += 1022;
            if (n < -1022) n = -1022;
        }
    }
    u.u = (uint64_t)(0x3ff + n) << 52;
    return x * u.d;
}

/*
 * Floor function for positive values, returning int32_t.
 */
static inline int32_t floor_to_int(double x) {
    return (int32_t)x;
}

/* ========== Float-specific helpers (32-bit only) ========== */

/* 2^24 and 2^-24 as floats for 24-bit chunk manipulation */
#define TWO24F   16777216.0f       /* 0x1p24f */
#define TWON24F  5.9604644775390625e-8f  /* 0x1p-24f */

/*
 * scalbnf_fast - Scale float x by 2^n (no 64-bit types)
 */
static inline float scalbnf_fast(float x, int n) {
    union { float f; uint32_t u; } scale;
    if (n > 127) {
        x *= 0x1p127f;
        n -= 127;
        if (n > 127) {
            x *= 0x1p127f;
            n -= 127;
            if (n > 127) n = 127;
        }
    } else if (n < -126) {
        x *= 0x1p-126f;
        n += 126;
        if (n < -126) {
            x *= 0x1p-126f;
            n += 126;
            if (n < -126) n = -126;
        }
    }
    scale.u = (uint32_t)(0x7f + n) << 23;
    return x * scale.f;
}

/*
 * floorf_to_int - Floor of float to int32_t
 */
static inline int32_t floorf_to_int(float x) {
    int32_t i = (int32_t)x;
    return (x < 0 && x != (float)i) ? i - 1 : i;
}

#endif /* REM_PIO2_COMMON_H */
