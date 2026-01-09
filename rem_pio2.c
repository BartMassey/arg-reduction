/*
 * rem_pio2.c - Double precision argument reduction for trigonometric functions
 *
 * Implements the Payne-Hanek algorithm for precise argument reduction.
 * Given x, computes n and r such that x = n*(pi/2) + r, where |r| <= pi/4.
 *
 * Reference: K.C. Ng, "Argument Reduction for Huge Arguments" (1992)
 *
 * Three code paths:
 *   1. Small |x| < pi/4: no reduction needed
 *   2. Medium |x| < 2^20 * pi/2: simple extended-precision reduction
 *   3. Large |x|: full Payne-Hanek algorithm
 */

#include "rem_pio2.h"
#include "rem_pio2_common.h"
#include "two_over_pi.h"
#include <fenv.h>

#pragma STDC FENV_ACCESS ON

/*
 * Additional constants for medium-range reduction.
 * pi/2 represented in multiple pieces for extended precision.
 * From fdlibm e_rem_pio2.c
 */
static const double
pio2_2  = 6.07710050630396597660e-11,  /* 0x3DD0B461 1A600000 */
pio2_2t = 2.02226624879595063154e-21,  /* 0x3BA3198A 2E037073 */
pio2_3  = 2.02226624871116645580e-21,  /* 0x3BA3198A 2E000000 */
pio2_3t = 8.47842766036889956997e-32;  /* 0x397B839A 252049C1 */

/* Threshold exponents (biased) */
#define SMALL_EXP  0x3e400000  /* |x| < 2^-27 */
#define MEDIUM_EXP 0x413921fb  /* |x| < 2^19 * pi/2 ~ 1.6e6 */
#define LARGE_EXP  0x7ff00000  /* Infinity/NaN */

/*
 * __kernel_rem_pio2 - Core Payne-Hanek reduction for large arguments
 *
 * Based on fdlibm/musl implementation.
 *
 * Input:
 *   x[]   - Double array containing the input broken into 24-bit chunks
 *   y[]   - Output array for reduced argument (y[0] + y[1])
 *   e0    - Exponent of x[0] (x[0] * 2^e0 gives actual scale)
 *   nx    - Number of entries in x[] (typically 3)
 *
 * Returns:
 *   n mod 8, where input = n * (pi/2) + (y[0] + y[1])
 */
static int __kernel_rem_pio2(double *x, double *y, int e0, int nx) {
    int32_t jz, jx, jv, jk, carry, n, i, j, k, m, q0, ih;
    int32_t iq[20];
    double z, fw, f[20], fq[20], q[20];

    /* Number of 2/pi terms needed for accurate computation */
    /* prec=2 means we want y[0] and y[1] */
    jk = 4;

    /* jx = nx - 1 */
    jx = nx - 1;

    /* jv = (e0 - 3) / 24; index into two_over_pi table */
    jv = (e0 - 3) / 24;
    if (jv < 0) jv = 0;

    /* q0 determines the binary point position */
    q0 = e0 - 24 * (jv + 1);

    /* Set up f[] from two_over_pi table */
    j = jv - jx;
    m = jx + jk;
    for (i = 0; i <= m; i++, j++) {
        f[i] = (j < 0) ? 0.0 : (double)two_over_pi[j];
    }

    /* Compute q[] = x * f (multi-precision multiply) */
    for (i = 0; i <= jk; i++) {
        fw = 0.0;
        for (j = 0; j <= jx; j++) {
            fw += x[j] * f[jx + i - j];
        }
        q[i] = fw;
    }

    jz = jk;

recompute:
    /* Distill q[] into iq[] in reverse order */
    for (i = 0, j = jz, z = q[jz]; j > 0; i++, j--) {
        fw = (double)((int32_t)(TWON24 * z));
        iq[i] = (int32_t)(z - TWO24 * fw);
        z = q[j - 1] + fw;
    }

    /* Compute n (mod 8) */
    z = scalbn_fast(z, q0);
    z -= 8.0 * floor(z * 0.125);
    n = (int32_t)z;
    z -= (double)n;

    ih = 0;
    if (q0 > 0) {
        i = iq[jz - 1] >> (24 - q0);
        n += i;
        iq[jz - 1] -= i << (24 - q0);
        ih = iq[jz - 1] >> (23 - q0);
    } else if (q0 == 0) {
        ih = iq[jz - 1] >> 23;
    } else if (z >= 0.5) {
        ih = 2;
    }

    /* ih determines if we need to adjust for rounding */
    if (ih > 0) {
        n += 1;
        carry = 0;
        for (i = 0; i < jz; i++) {
            j = iq[i];
            if (carry == 0) {
                if (j != 0) {
                    carry = 1;
                    iq[i] = 0x1000000 - j;
                }
            } else {
                iq[i] = 0xffffff - j;
            }
        }
        if (q0 > 0) {
            switch (q0) {
            case 1: iq[jz - 1] &= 0x7fffff; break;
            case 2: iq[jz - 1] &= 0x3fffff; break;
            }
        }
        if (ih == 2) {
            z = 1.0 - z;
            if (carry != 0)
                z -= scalbn_fast(1.0, q0);
        }
    }

    /* Check for zero result requiring recomputation */
    if (z == 0.0) {
        j = 0;
        for (i = jz - 1; i >= jk; i--) j |= iq[i];
        if (j == 0) {
            for (k = 1; iq[jk - k] == 0; k++)
                ;
            for (i = jz + 1; i <= jz + k; i++) {
                f[jx + i] = (double)two_over_pi[jv + i];
                fw = 0.0;
                for (j = 0; j <= jx; j++)
                    fw += x[j] * f[jx + i - j];
                q[i] = fw;
            }
            jz += k;
            goto recompute;
        }
    }

    /* Convert iq[] to floating-point result in fq[] */
    if (z == 0.0) {
        jz -= 1;
        q0 -= 24;
        while (iq[jz] == 0) {
            jz--;
            q0 -= 24;
        }
    } else {
        z = scalbn_fast(z, -q0);
        if (z >= TWO24) {
            fw = (double)((int32_t)(TWON24 * z));
            iq[jz] = (int32_t)(z - TWO24 * fw);
            jz++;
            q0 += 24;
            iq[jz] = (int32_t)fw;
        } else {
            iq[jz] = (int32_t)z;
        }
    }

    /* Convert iq[] to floating-point fq[] with proper scaling */
    fw = scalbn_fast(1.0, q0);
    for (i = jz; i >= 0; i--) {
        fq[i] = fw * (double)iq[i];
        fw *= TWON24;
    }

    /* Compute y[0] and y[1] from fq[] */
    /* Sum from least significant to most significant for accuracy */
    fq[jz + 1] = 0.0;
    for (i = jz; i >= 0; i--) {
        fw = fq[i + 1] + fq[i];
        fq[i + 1] = fq[i] - (fw - fq[i + 1]);
        fq[i] = fw;
    }

    /* fq[0] is the main result, fq[1] is the correction */
    fw = 0.0;
    for (i = jz; i >= 1; i--)
        fw += fq[i];

    if (ih == 0) {
        y[0] = fq[0];
        y[1] = fw;
    } else {
        y[0] = -fq[0];
        y[1] = -fw;
    }

    /* Final multiplication by pi/2 */
    {
        double h = y[0], t = y[1];
        double p1 = pio2_1;
        double p1t = pio2_1t;
        y[0] = h * p1;
        y[1] = t * p1 + h * p1t;
    }

    return n & 7;
}

/*
 * rem_pio2 - Main entry point for double precision reduction
 *
 * This function is designed to produce correctly rounded results
 * regardless of the current IEEE rounding mode by forcing round-to-nearest
 * internally.
 */
int rem_pio2(double x, double y[2]) {
    double z, w, t, r, fn;
    double tx[3], ty[2];
    uint32_t hx, lx;
    int32_t e0, i, j, n, nx, ix;
    int saved_round_mode;

    hx = get_high_word(x);
    ix = hx & 0x7fffffff;

    /* Handle small arguments: |x| < pi/4 (approximately) */
    if (ix <= 0x3fe921fb) {
        /* |x| < pi/4, no reduction needed - no arithmetic, rounding mode irrelevant */
        y[0] = x;
        y[1] = 0.0;
        return 0;
    }

    /* Save current rounding mode and set to round-to-nearest for consistent results */
    saved_round_mode = fegetround();
    fesetround(FE_TONEAREST);

    /* Handle very small arguments (optimization) */
    if (ix < 0x4002d97c) {
        /* |x| < 3*pi/4, special case */
        if (!(hx & SIGN_MASK_D)) {
            /* x in (pi/4, 3*pi/4) - positive */
            z = x - pio2_1;
            if (ix != 0x3ff921fb) {
                /* Normal case */
                y[0] = z - pio2_1t;
                y[1] = (z - y[0]) - pio2_1t;
            } else {
                /* x very close to pi/2 */
                z -= pio2_2;
                y[0] = z - pio2_2t;
                y[1] = (z - y[0]) - pio2_2t;
            }
            fesetround(saved_round_mode);
            return 1;
        } else {
            /* x in (-3*pi/4, -pi/4) */
            z = x + pio2_1;
            if (ix != 0x3ff921fb) {
                y[0] = z + pio2_1t;
                y[1] = (z - y[0]) + pio2_1t;
            } else {
                z += pio2_2;
                y[0] = z + pio2_2t;
                y[1] = (z - y[0]) + pio2_2t;
            }
            fesetround(saved_round_mode);
            return -1 & 7;  /* Returns 7 (which is -1 mod 8, giving 3 mod 4) */
        }
    }

    /* Handle medium arguments: |x| < 2^20 * pi/2 */
    if (ix < 0x413921fb) {
        /* Medium size argument */
        t = fabs(x);
        fn = floor(t * inv_pio2 + 0.5);  /* n = nint(x / (pi/2)) */
        n = (int32_t)fn;
        r = t - fn * pio2_1;
        w = fn * pio2_1t;

        /* First subtraction, may have cancellation */
        j = ix >> 20;
        y[0] = r - w;
        i = j - ((get_high_word(y[0]) >> 20) & 0x7ff);

        if (i > 16) {
            /* Table-based correction needed for more precision */
            t = r;
            w = fn * pio2_2;
            r = t - w;
            w = fn * pio2_2t - ((t - r) - w);
            y[0] = r - w;
            i = j - ((get_high_word(y[0]) >> 20) & 0x7ff);

            if (i > 49) {
                /* Third iteration (rare) */
                t = r;
                w = fn * pio2_3;
                r = t - w;
                w = fn * pio2_3t - ((t - r) - w);
                y[0] = r - w;
            }
        }

        y[1] = (r - y[0]) - w;

        fesetround(saved_round_mode);
        if (hx & SIGN_MASK_D) {
            y[0] = -y[0];
            y[1] = -y[1];
            return (-n) & 7;
        }
        return n & 7;
    }

    /* Handle infinity and NaN */
    if (ix >= 0x7ff00000) {
        fesetround(saved_round_mode);
        y[0] = y[1] = x - x;  /* NaN */
        return 0;
    }

    /* Large argument: use Payne-Hanek reduction */
    lx = get_low_word(x);

    /* Set z = scalbn(|x|, -e0) where e0 is chosen so that z is in [1, 2) */
    e0 = (ix >> 20) - 1046;  /* e0 = ilogb(x) - 23 */
    z = make_double(ix - (e0 << 20), lx);

    /* Break z into 24-bit chunks */
    for (i = 0; i < 2; i++) {
        tx[i] = (double)floor_to_int(z);
        z = (z - tx[i]) * TWO24;
    }
    tx[2] = z;

    /* We have 3 chunks, skip trailing zeros */
    nx = 3;
    if (tx[2] == 0.0) nx = 2;
    if (tx[1] == 0.0) nx = 1;

    n = __kernel_rem_pio2(tx, ty, e0, nx);

    fesetround(saved_round_mode);
    if (hx & SIGN_MASK_D) {
        y[0] = -ty[0];
        y[1] = -ty[1];
        return (-n) & 7;
    }
    y[0] = ty[0];
    y[1] = ty[1];
    return n & 7;
}

/*
 * rem_pio2_simple - Simple wrapper returning just y[0]
 */
double rem_pio2_simple(double x, int *n) {
    double y[2];
    int quadrant = rem_pio2(x, y);
    if (n) *n = quadrant & 3;
    return y[0];
}
