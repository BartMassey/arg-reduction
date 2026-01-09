/*
 * rem_pio2.h - Precise argument reduction for trigonometric functions
 *
 * This module implements the Payne-Hanek algorithm for reducing any
 * floating-point argument x to the range [-pi/4, pi/4] for use in
 * computing trigonometric functions.
 *
 * Given x, computes:
 *   n = k mod 4  (quadrant indicator)
 *   r           (reduced argument, |r| <= pi/4)
 *
 * Such that x = k * (pi/2) + r, where k is an integer.
 *
 * Reference: K.C. Ng, "Argument Reduction for Huge Arguments: Good to
 *            the Last Bit" (1992)
 *
 * This implementation handles the full IEEE double/float range.
 */

#ifndef REM_PIO2_H
#define REM_PIO2_H

#ifdef __cplusplus
extern "C" {
#endif

/* ========== Double Precision API ========== */

/*
 * rem_pio2 - Compute x mod (pi/2) with extended precision output
 *
 * Parameters:
 *   x    - Input argument (any finite double)
 *   y    - Output array of size 2: y[0] + y[1] approximates the
 *          reduced argument r with extra precision.
 *
 * Returns:
 *   n = (k mod 4), where x = k * (pi/2) + r
 *
 * The reduced argument satisfies |y[0] + y[1]| <= pi/4.
 * y[1] is a small correction term providing extra precision beyond
 * what a single double can represent. This is important for
 * computing sin/cos with full accuracy.
 *
 * The quadrant n determines which trig function to use:
 *   n=0: sin(x) = sin(r),  cos(x) = cos(r)
 *   n=1: sin(x) = cos(r),  cos(x) = -sin(r)
 *   n=2: sin(x) = -sin(r), cos(x) = -cos(r)
 *   n=3: sin(x) = -cos(r), cos(x) = sin(r)
 *
 * Special cases:
 *   - If x is NaN, returns NaN in y[0], y[1]=0, return value undefined
 *   - If x is +/-Inf, returns NaN in y[0], y[1]=0, return value undefined
 */
int rem_pio2(double x, double y[2]);

/*
 * rem_pio2_simple - Simple API returning just the reduced argument
 *
 * Parameters:
 *   x    - Input argument (any finite double)
 *   n    - Output: quadrant indicator (k mod 4)
 *
 * Returns:
 *   Reduced argument r where x = k * (pi/2) + r
 *
 * This is a convenience wrapper around rem_pio2() that returns
 * only y[0]. Use the full API when maximum accuracy is needed.
 */
double rem_pio2_simple(double x, int *n);


/* ========== Single Precision API ========== */

/*
 * rem_pio2f - Single precision with extended output
 *
 * Parameters:
 *   x    - Input argument (any finite float)
 *   y    - Output array of size 2: y[0] + y[1] approximates r
 *
 * Returns:
 *   n = (k mod 4), where x = k * (pi/2) + r
 *
 * Same semantics as rem_pio2() but for single precision.
 */
int rem_pio2f(float x, float y[2]);

/*
 * rem_pio2f_simple - Simple single precision API
 *
 * Parameters:
 *   x    - Input argument (any finite float)
 *   n    - Output: quadrant indicator (k mod 4)
 *
 * Returns:
 *   Reduced argument r where x = k * (pi/2) + r
 */
float rem_pio2f_simple(float x, int *n);

#ifdef __cplusplus
}
#endif

#endif /* REM_PIO2_H */
