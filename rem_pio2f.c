/*
 * rem_pio2f.c - Single precision argument reduction for trigonometric functions
 *
 * For single precision, we can leverage the double precision implementation
 * since IEEE double can exactly represent all IEEE float values.
 *
 * For small to medium floats, we use a simplified algorithm.
 * For large floats, we call the double precision kernel.
 *
 * This function produces correctly rounded results regardless of the current
 * IEEE rounding mode by forcing round-to-nearest internally.
 */

#include "rem_pio2.h"
#include "rem_pio2_common.h"
#include "two_over_pi.h"
#include <fenv.h>

#pragma STDC FENV_ACCESS ON

/*
 * Constants for single precision
 * pi/2 in extended precision for float arithmetic
 */
static const double
pio2_1_f  = 1.57079631090164184570e+00,  /* First 25 bits of pi/2 */
pio2_1t_f = 1.58932547735281966916e-08;  /* pi/2 - pio2_1_f */

/*
 * rem_pio2f - Single precision argument reduction
 *
 * Since float has only 24 bits of precision and exponent range up to 127,
 * we can use double arithmetic for most of the work.
 */
int rem_pio2f(float x, float y[2]) {
    double w, r, fn;
    int32_t n, ix, hx;
    int saved_round_mode;

    hx = (int32_t)float_to_bits(x);
    ix = hx & 0x7fffffff;

    /* Handle small arguments: |x| <= pi/4 */
    /* 0x3f490fdb is float representation of pi/4 */
    if (ix <= 0x3f490fdb) {
        /* |x| < pi/4, no reduction needed - no arithmetic, rounding mode irrelevant */
        y[0] = x;
        y[1] = 0.0f;
        return 0;
    }

    /* Save current rounding mode and set to round-to-nearest for consistent results */
    saved_round_mode = fegetround();
    fesetround(FE_TONEAREST);

    /* Handle |x| < 9*pi/4 */
    if (ix < 0x4016cbe4) {
        if (ix < 0x4002d97c) {
            /* |x| < 3*pi/4 */
            if (hx > 0) {
                r = (double)x - pio2_1_f;
                y[0] = (float)(r - pio2_1t_f);
                y[1] = (float)((r - (double)y[0]) - pio2_1t_f);
                fesetround(saved_round_mode);
                return 1;
            } else {
                r = (double)x + pio2_1_f;
                y[0] = (float)(r + pio2_1t_f);
                y[1] = (float)((r - (double)y[0]) + pio2_1t_f);
                fesetround(saved_round_mode);
                return 7;  /* -1 mod 8 -> 3 mod 4 */
            }
        } else {
            /* 3*pi/4 <= |x| < 9*pi/4 */
            if (hx > 0) {
                r = (double)x - 2.0 * pio2_1_f;
                w = 2.0 * pio2_1t_f;
                y[0] = (float)(r - w);
                y[1] = (float)((r - (double)y[0]) - w);
                fesetround(saved_round_mode);
                return 2;
            } else {
                r = (double)x + 2.0 * pio2_1_f;
                w = 2.0 * pio2_1t_f;
                y[0] = (float)(r + w);
                y[1] = (float)((r - (double)y[0]) + w);
                fesetround(saved_round_mode);
                return 6;  /* -2 mod 8 -> 2 mod 4 */
            }
        }
    }

    /* Handle medium arguments using double precision */
    if (ix < 0x49800000) {
        /* |x| < 2^20 * pi/2 (in float representation) */
        w = (double)x;
        fn = floor(w * inv_pio2 + 0.5);
        n = (int32_t)fn;
        r = w - fn * pio2_1;
        w = fn * pio2_1t;
        y[0] = (float)(r - w);
        y[1] = (float)((r - (double)y[0]) - w);

        fesetround(saved_round_mode);
        if (hx < 0) {
            y[0] = -y[0];
            y[1] = -y[1];
            return (-n) & 7;
        }
        return n & 7;
    }

    /* Handle infinity and NaN */
    if (ix >= 0x7f800000) {
        fesetround(saved_round_mode);
        y[0] = y[1] = x - x;  /* NaN */
        return 0;
    }

    /* Large argument: use double precision Payne-Hanek */
    /* For float, max exponent is 127, much simpler than double */

    /* Convert to double and use rem_pio2 */
    /* Note: Keep round-to-nearest for the float conversions to ensure consistency */
    double yd[2];
    n = rem_pio2((double)x, yd);
    y[0] = (float)yd[0];
    y[1] = (float)yd[1];

    fesetround(saved_round_mode);
    return n & 7;
}

/*
 * rem_pio2f_simple - Simple wrapper returning just y[0]
 */
float rem_pio2f_simple(float x, int *n) {
    float y[2];
    int quadrant = rem_pio2f(x, y);
    if (n) *n = quadrant & 3;
    return y[0];
}
