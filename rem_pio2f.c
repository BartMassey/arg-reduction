/*
 * rem_pio2f.c - Single precision argument reduction for trigonometric functions
 *
 * Pure 32-bit implementation: uses only float and int32_t/uint32_t types.
 * No double or 64-bit integer types are used.
 *
 * This function produces correctly rounded results regardless of the current
 * IEEE rounding mode by forcing round-to-nearest internally.
 */

#include "rem_pio2.h"
#include "rem_pio2_common.h"
#include "two_over_pi.h"
#include <fenv.h>
#include "fenv_access.h"

/*
 * __kernel_rem_pio2f - Payne-Hanek reduction for large float arguments
 *
 * Pure 32-bit implementation using float arithmetic.
 * Based on the same algorithm as the double-precision kernel.
 *
 * Input:
 *   x[]  - Float array containing the input broken into 24-bit chunks
 *   y[]  - Output array for reduced argument (y[0] + y[1])
 *   e0   - Exponent of x[0] (x[0] * 2^e0 gives actual scale)
 *   nx   - Number of entries in x[] (typically 1-2 for float)
 *
 * Returns:
 *   n mod 8, where input = n * (pi/2) + (y[0] + y[1])
 */
static int __kernel_rem_pio2f(float *x, float *y, int e0, int nx) {
    int32_t jz, jx, jv, jk, carry, n, i, j, k, m, q0, ih;
    int32_t iq[10];
    float z, fw, f[10], fq[10], q[10];

    /* jk = number of terms needed for precision */
    jk = 3;

    /* jx = nx - 1 */
    jx = nx - 1;

    /* jv = starting index into two_over_pi table */
    jv = (e0 - 3) / 24;
    if (jv < 0) jv = 0;

    /* q0 determines the binary point position */
    q0 = e0 - 24 * (jv + 1);

    /* Set up f[] from two_over_pi_f table */
    j = jv - jx;
    m = jx + jk;
    for (i = 0; i <= m; i++, j++) {
        f[i] = (j < 0) ? 0.0f : two_over_pi_f[j];
    }

    /* Compute q[] = x * f (multi-precision multiply) */
    for (i = 0; i <= jk; i++) {
        fw = 0.0f;
        for (j = 0; j <= jx; j++) {
            fw += x[j] * f[jx + i - j];
        }
        q[i] = fw;
    }

    jz = jk;

recompute:
    /* Distill q[] into iq[] in reverse order */
    for (i = 0, j = jz, z = q[jz]; j > 0; i++, j--) {
        fw = (float)floorf_to_int(TWON24F * z);
        iq[i] = (int32_t)(z - TWO24F * fw);
        z = q[j - 1] + fw;
    }

    /* Compute n (mod 8) */
    z = scalbnf_fast(z, q0);
    z -= 8.0f * (float)floorf_to_int(z * 0.125f);
    n = (int32_t)z;
    z -= (float)n;

    ih = 0;
    if (q0 > 0) {
        i = iq[jz - 1] >> (24 - q0);
        n += i;
        iq[jz - 1] -= i << (24 - q0);
        ih = iq[jz - 1] >> (23 - q0);
    } else if (q0 == 0) {
        ih = iq[jz - 1] >> 23;
    } else if (z >= 0.5f) {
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
            z = 1.0f - z;
            if (carry != 0)
                z -= scalbnf_fast(1.0f, q0);
        }
    }

    /* Check for zero result requiring recomputation */
    if (z == 0.0f) {
        j = 0;
        for (i = jz - 1; i >= jk; i--) j |= iq[i];
        if (j == 0) {
            for (k = 1; iq[jk - k] == 0; k++)
                ;
            for (i = jz + 1; i <= jz + k; i++) {
                f[jx + i] = two_over_pi_f[jv + i];
                fw = 0.0f;
                for (j = 0; j <= jx; j++)
                    fw += x[j] * f[jx + i - j];
                q[i] = fw;
            }
            jz += k;
            goto recompute;
        }
    }

    /* Convert iq[] to floating-point result in fq[] */
    if (z == 0.0f) {
        jz -= 1;
        q0 -= 24;
        while (iq[jz] == 0) {
            jz--;
            q0 -= 24;
        }
    } else {
        z = scalbnf_fast(z, -q0);
        if (z >= TWO24F) {
            fw = (float)floorf_to_int(TWON24F * z);
            iq[jz] = (int32_t)(z - TWO24F * fw);
            jz++;
            q0 += 24;
            iq[jz] = (int32_t)fw;
        } else {
            iq[jz] = (int32_t)z;
        }
    }

    /* Convert iq[] to floating-point fq[] with proper scaling */
    fw = scalbnf_fast(1.0f, q0);
    for (i = jz; i >= 0; i--) {
        fq[i] = fw * (float)iq[i];
        fw *= TWON24F;
    }

    /* Compute y[0] and y[1] from fq[] */
    /* Sum from least significant to most significant for accuracy */
    fq[jz + 1] = 0.0f;
    for (i = jz; i >= 0; i--) {
        fw = fq[i + 1] + fq[i];
        fq[i + 1] = fq[i] - (fw - fq[i + 1]);
        fq[i] = fw;
    }

    /* fq[0] is the main result, sum the rest for correction */
    fw = 0.0f;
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
        float h = y[0], t = y[1];
        y[0] = h * pio2f_hi;
        y[1] = t * pio2f_hi + h * pio2f_lo;
    }

    return n & 7;
}

/*
 * rem_pio2f - Single precision argument reduction
 *
 * Uses pure 32-bit float arithmetic (no doubles, no 64-bit integers).
 */
int rem_pio2f(float x, float y[2]) {
    float t, fn, r, w;
    float tx[2];
    int32_t n, ix, hx, e0, nx;
    int saved_round_mode;

    hx = (int32_t)float_to_bits(x);
    ix = hx & 0x7fffffff;

    /* Handle small arguments: |x| <= pi/4 */
    if (ix <= 0x3f490fdb) {
        y[0] = x;
        y[1] = 0.0f;
        return 0;
    }

    /* Save current rounding mode and set to round-to-nearest */
    saved_round_mode = fegetround();
    fesetround(FE_TONEAREST);

    /* Handle |x| < 4*pi */
    if (ix < 0x4096cbe4) {
        t = (hx > 0) ? x : -x;
        fn = (float)floorf_to_int(t * inv_pio2_f + 0.5f);
        n = (int32_t)fn;
        r = t - fn * pio2_1f;
        w = fn * pio2_1tf;
        y[0] = r - w;
        y[1] = (r - y[0]) - w;

        fesetround(saved_round_mode);
        if (hx < 0) {
            y[0] = -y[0];
            y[1] = -y[1];
            return (-n) & 7;
        }
        return n & 7;
    }

    /* Handle medium arguments: 4*pi <= |x| < 2^7 * pi/2 */
    if (ix < 0x42c90fdb) {
        t = (hx > 0) ? x : -x;
        fn = (float)floorf_to_int(t * inv_pio2_f + 0.5f);
        n = (int32_t)fn;
        r = t - fn * pio2_1f;
        w = fn * pio2_1tf;
        y[0] = r - w;
        y[1] = (r - y[0]) - w;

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

    /* Large argument: use Payne-Hanek with pure float arithmetic */
    t = (hx > 0) ? x : -x;

    /* Extract exponent and create normalized representation */
    e0 = ((ix >> 23) & 0xff) - (127 + 23);  /* e0 = ilogb(x) - 23 */

    /* Create z = scalbn(|x|, -e0) so z is in [1, 2) */
    {
        union { float f; uint32_t u; } u;
        u.u = (ix & 0x007fffff) | 0x3f800000;  /* 1.mantissa */
        t = u.f;
    }

    /* Break into 24-bit chunks */
    tx[0] = (float)floorf_to_int(t);
    tx[1] = (t - tx[0]) * TWO24F;

    nx = 2;
    if (tx[1] == 0.0f) nx = 1;

    n = __kernel_rem_pio2f(tx, y, e0, nx);

    fesetround(saved_round_mode);
    if (hx < 0) {
        y[0] = -y[0];
        y[1] = -y[1];
        return (-n) & 7;
    }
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
