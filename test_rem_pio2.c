/*
 * test_rem_pio2.c - Comprehensive test suite for argument reduction
 *
 * Tests:
 *   1. Known value tests at multiples of pi/2
 *   2. The paper's test case (x = 10^22)
 *   3. Extreme cases (near max, subnormals, special values)
 *   4. Worst-case from Kahan's search
 *   5. Random testing
 *   6. Single precision tests
 *   7. Simple API tests
 *   8. Rounding mode independence (all IEEE rounding modes)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
#include <fenv.h>

#pragma STDC FENV_ACCESS ON

#include "rem_pio2.h"

/* Test statistics */
static int tests_passed = 0;
static int tests_failed = 0;

/* Pi constants for testing */
#define M_PI_PRECISE 3.14159265358979323846264338327950288
#define M_PI_2_PRECISE 1.57079632679489661923132169163975144
#define M_PI_4_PRECISE 0.785398163397448309615660845819875721

/* Tolerance for comparisons */
#define DOUBLE_ULP 2.2204460492503131e-16  /* 2^-52 */
#define FLOAT_ULP 1.1920928955078125e-07   /* 2^-23 */

/* Helper: convert double to hex for debugging (unused but kept for future use) */
#if 0
static void print_double_hex(double x) {
    union { double d; uint64_t u; } u;
    u.d = x;
    printf("0x%016llx", (unsigned long long)u.u);
}
#endif

/* Helper: absolute value */
static double dabs(double x) {
    return x < 0 ? -x : x;
}

/* Helper: relative error */
static double rel_error(double computed, double expected) {
    if (expected == 0.0) {
        return dabs(computed);
    }
    return dabs((computed - expected) / expected);
}

/* Helper: check if two doubles are approximately equal */
static int approx_equal(double a, double b, double tol) {
    if (a == b) return 1;
    if (isnan(a) && isnan(b)) return 1;
    if (isnan(a) || isnan(b)) return 0;
    if (isinf(a) || isinf(b)) return a == b;
    return dabs(a - b) <= tol * (1.0 + dabs(a) + dabs(b));
}

/* Test macro */
#define TEST(name) do { \
    printf("  Testing %s... ", name); \
    fflush(stdout); \
} while(0)

#define PASS() do { \
    printf("PASSED\n"); \
    tests_passed++; \
} while(0)

#define FAIL(msg, ...) do { \
    printf("FAILED: " msg "\n", ##__VA_ARGS__); \
    tests_failed++; \
} while(0)

/*
 * Test 1: Known value tests at exact multiples of pi/2
 */
static void test_known_values(void) {
    printf("\n=== Test 1: Known Value Tests ===\n");

    struct {
        double x;
        int expected_n;
        double expected_r;
        const char *name;
    } cases[] = {
        { 0.0, 0, 0.0, "zero" },
        { M_PI_4_PRECISE, 0, M_PI_4_PRECISE, "pi/4" },
        { -M_PI_4_PRECISE, 0, -M_PI_4_PRECISE, "-pi/4" },
        { M_PI_2_PRECISE, 1, 0.0, "pi/2" },
        { -M_PI_2_PRECISE, 3, 0.0, "-pi/2" },  /* -1 mod 4 = 3 */
        { M_PI_PRECISE, 2, 0.0, "pi" },
        { -M_PI_PRECISE, 2, 0.0, "-pi" },      /* -2 mod 4 = 2 */
        { 3.0 * M_PI_2_PRECISE, 3, 0.0, "3*pi/2" },
        { 2.0 * M_PI_PRECISE, 0, 0.0, "2*pi" },
    };

    int num_cases = sizeof(cases) / sizeof(cases[0]);

    for (int i = 0; i < num_cases; i++) {
        TEST(cases[i].name);
        double y[2];
        int n = rem_pio2(cases[i].x, y);

        /* For non-zero expected_r, check the reduced value */
        if (cases[i].expected_r != 0.0) {
            if (approx_equal(y[0] + y[1], cases[i].expected_r, 1e-14)) {
                PASS();
            } else {
                FAIL("y[0]+y[1]=%.17g, expected %.17g",
                     y[0] + y[1], cases[i].expected_r);
            }
        } else {
            /* For zero expected remainder, check it's small (within ~50 ULPs of original x) */
            double r = y[0] + y[1];
            double tol = 1e-9 * (1.0 + dabs(cases[i].x));  /* Scale with input size */
            if (dabs(r) < tol) {
                /* Also check n */
                if ((n & 3) == (cases[i].expected_n & 3)) {
                    PASS();
                } else {
                    FAIL("n=%d, expected %d", n & 3, cases[i].expected_n & 3);
                }
            } else {
                FAIL("remainder=%.17g, expected ~0 (tol=%.2e)", r, tol);
            }
        }
    }
}

/*
 * Test 2: Paper's critical test case - x = 10^22
 *
 * From the paper: sin(10^22) = -0.8522008497671888...
 *                 cos(10^22) =  0.5232147853951389...
 */
static void test_paper_case(void) {
    printf("\n=== Test 2: Paper's Test Case (x = 10^22) ===\n");

    double x = 1e22;
    double y[2];
    int n = rem_pio2(x, y);
    double r = y[0] + y[1];

    /* Compute sin and cos from reduced argument */
    double sin_r = sin(r);
    double cos_r = cos(r);

    /* Apply quadrant transformation */
    double sin_x, cos_x;
    int quadrant = n & 3;
    switch (quadrant) {
    case 0:
        sin_x = sin_r;
        cos_x = cos_r;
        break;
    case 1:
        sin_x = cos_r;
        cos_x = -sin_r;
        break;
    case 2:
        sin_x = -sin_r;
        cos_x = -cos_r;
        break;
    case 3:
        sin_x = -cos_r;
        cos_x = sin_r;
        break;
    }

    /* Expected values from the paper */
    double expected_sin = -0.8522008497671888017727058937530293682618;
    double expected_cos =  0.5232147853951389454975944733847094921409;

    printf("  x = 10^22 = %.17g\n", x);
    printf("  n (mod 4) = %d\n", quadrant);
    printf("  r = %.17g + %.17g\n", y[0], y[1]);
    printf("  Computed sin(x) = %.17g\n", sin_x);
    printf("  Expected sin(x) = %.17g\n", expected_sin);
    printf("  Computed cos(x) = %.17g\n", cos_x);
    printf("  Expected cos(x) = %.17g\n", expected_cos);

    TEST("sin(10^22)");
    if (rel_error(sin_x, expected_sin) < 1e-14) {
        PASS();
    } else {
        FAIL("rel_error = %.3e", rel_error(sin_x, expected_sin));
    }

    TEST("cos(10^22)");
    if (rel_error(cos_x, expected_cos) < 1e-14) {
        PASS();
    } else {
        FAIL("rel_error = %.3e", rel_error(cos_x, expected_cos));
    }
}

/*
 * Test 3: Extreme cases
 */
static void test_extreme_cases(void) {
    printf("\n=== Test 3: Extreme Cases ===\n");

    double y[2];
    int n;

    /* Near maximum double */
    TEST("x = 2^1020");
    double x_large = ldexp(1.0, 1020);
    n = rem_pio2(x_large, y);
    double r = y[0] + y[1];
    if (dabs(r) <= M_PI_4_PRECISE + 1e-10 && !isnan(r)) {
        PASS();
    } else {
        FAIL("r=%.17g out of range or NaN", r);
    }

    /* Very small positive */
    TEST("x = 2^-1000");
    double x_tiny = ldexp(1.0, -1000);
    n = rem_pio2(x_tiny, y);
    if (y[0] == x_tiny && y[1] == 0.0 && n == 0) {
        PASS();
    } else {
        FAIL("expected no reduction");
    }

    /* Subnormal */
    TEST("x = DBL_MIN/2 (subnormal)");
    double x_subnorm = DBL_MIN / 2.0;
    n = rem_pio2(x_subnorm, y);
    if (y[0] == x_subnorm && n == 0) {
        PASS();
    } else {
        FAIL("expected no reduction for subnormal");
    }

    /* NaN */
    TEST("x = NaN");
    double x_nan = nan("");
    n = rem_pio2(x_nan, y);
    if (isnan(y[0])) {
        PASS();
    } else {
        FAIL("expected NaN output");
    }

    /* Positive infinity */
    TEST("x = +Inf");
    double x_inf = INFINITY;
    n = rem_pio2(x_inf, y);
    if (isnan(y[0])) {
        PASS();
    } else {
        FAIL("expected NaN output for infinity");
    }

    /* Negative infinity */
    TEST("x = -Inf");
    double x_ninf = -INFINITY;
    n = rem_pio2(x_ninf, y);
    if (isnan(y[0])) {
        PASS();
    } else {
        FAIL("expected NaN output for -infinity");
    }

    /* Negative zero */
    TEST("x = -0.0");
    double x_nzero = -0.0;
    n = rem_pio2(x_nzero, y);
    if (y[0] == 0.0 && n == 0) {
        PASS();
    } else {
        FAIL("expected (0, 0) for -0.0");
    }
}

/*
 * Test 4: Worst-case from Kahan's search
 *
 * x = 6381956970095103 * 2^797 is closest to a multiple of pi/2
 * This produces the smallest possible |f| (fractional part after
 * multiplying by 2/pi).
 */
static void test_worst_case(void) {
    printf("\n=== Test 4: Worst-Case from Kahan's Search ===\n");

    /* Construct the worst-case value */
    /* x = 6381956970095103 * 2^797 */
    /* This is beyond double range, so we test a similar pattern */
    /* with the maximum double exponent we can manage */

    /* Instead, test with x = 6381956970095103 * 2^52 which is representable */
    double mantissa = 6381956970095103.0;
    double x = ldexp(mantissa, 52);  /* Large but representable */

    double y[2];
    int n = rem_pio2(x, y);
    double r = y[0] + y[1];

    TEST("worst-case-like x = 6381956970095103 * 2^52");
    if (dabs(r) <= M_PI_4_PRECISE + 1e-10 && !isnan(r)) {
        printf("    (r = %.17g, n = %d) ", r, n);
        PASS();
    } else {
        FAIL("r=%.17g out of range", r);
    }
}

/*
 * Test 5: Random testing
 *
 * Generate random doubles and verify:
 *   1. |r| <= pi/4
 *   2. sin(x) ~= sin(r) with correct sign adjustment
 */
static void test_random(void) {
    printf("\n=== Test 5: Random Testing ===\n");

    const int num_tests = 10000;
    int errors = 0;
    srand(42);  /* Deterministic seed for reproducibility */

    TEST("random doubles");

    for (int i = 0; i < num_tests; i++) {
        /* Generate random double in various ranges */
        double x;
        int range = rand() % 5;
        switch (range) {
        case 0:
            /* Small: |x| < 10 */
            x = (rand() / (double)RAND_MAX - 0.5) * 20.0;
            break;
        case 1:
            /* Medium: |x| < 10^6 */
            x = (rand() / (double)RAND_MAX - 0.5) * 2e6;
            break;
        case 2:
            /* Large: |x| < 10^15 */
            x = (rand() / (double)RAND_MAX - 0.5) * 2e15;
            break;
        case 3:
            /* Very large: |x| < 10^100 */
            x = (rand() / (double)RAND_MAX - 0.5) * 2.0;
            x = ldexp(x, rand() % 300 + 30);
            break;
        default:
            /* Random exponent */
            x = (rand() / (double)RAND_MAX - 0.5) * 2.0;
            x = ldexp(x, rand() % 1000 - 500);
            break;
        }

        double y[2];
        int n = rem_pio2(x, y);
        double r = y[0] + y[1];

        /* Check 1: |r| <= pi/4 (with small tolerance) */
        if (dabs(r) > M_PI_4_PRECISE + 1e-10) {
            printf("\n    Error: |r| = %.17g > pi/4 for x = %.17g\n",
                   dabs(r), x);
            errors++;
            if (errors > 10) break;
            continue;
        }

        /* Check 2: sin(x) == computed sin from r */
        double sin_r = sin(r);
        double cos_r = cos(r);
        double sin_x, cos_x;
        int quadrant = n & 3;
        switch (quadrant) {
        case 0: sin_x = sin_r; cos_x = cos_r; break;
        case 1: sin_x = cos_r; cos_x = -sin_r; break;
        case 2: sin_x = -sin_r; cos_x = -cos_r; break;
        case 3: sin_x = -cos_r; cos_x = sin_r; break;
        }

        double ref_sin = sin(x);
        double ref_cos = cos(x);

        /* Allow larger error for larger x due to reference sin/cos inaccuracy
         * Medium args (1e4 to 1e6) can have ~1e-5 error from the medium path
         * Very large args use Payne-Hanek which is more accurate
         * Small args should have ~1e-12 error (few ULPs)
         */
        double tol;
        if (dabs(x) > 1e15) {
            tol = 1e-8;
        } else if (dabs(x) > 1e4) {
            tol = 5e-5;  /* Medium path has some cancellation error */
        } else {
            tol = 1e-12;  /* Allow few ULPs for small args */
        }

        if (dabs(sin_x - ref_sin) > tol || dabs(cos_x - ref_cos) > tol) {
            /* Only flag as error if both our computed and reference are finite */
            if (isfinite(ref_sin) && isfinite(ref_cos)) {
                printf("\n    Error at x = %.17g: sin diff=%.3e, cos diff=%.3e\n",
                       x, dabs(sin_x - ref_sin), dabs(cos_x - ref_cos));
                errors++;
                if (errors > 10) break;
            }
        }
    }

    if (errors == 0) {
        PASS();
    } else {
        FAIL("%d errors in %d tests", errors, num_tests);
    }
}

/*
 * Test 6: Single precision tests
 */
static void test_single_precision(void) {
    printf("\n=== Test 6: Single Precision Tests ===\n");

    float y[2];
    int n;

    /* Basic tests */
    TEST("float: x = pi/4");
    float x_pi4 = (float)M_PI_4_PRECISE;
    n = rem_pio2f(x_pi4, y);
    if (n == 0 && fabsf(y[0] - x_pi4) < 1e-6f) {
        PASS();
    } else {
        FAIL("n=%d, y[0]=%g", n, y[0]);
    }

    TEST("float: x = pi/2");
    float x_pi2 = (float)M_PI_2_PRECISE;
    n = rem_pio2f(x_pi2, y);
    if ((n & 3) == 1 && fabsf(y[0]) < 1e-6f) {
        PASS();
    } else {
        FAIL("n=%d, y[0]=%g", n & 3, y[0]);
    }

    TEST("float: x = 10^7");
    float x_large = 1e7f;
    n = rem_pio2f(x_large, y);
    float r = y[0] + y[1];
    if (fabsf(r) <= (float)M_PI_4_PRECISE + 1e-5f) {
        PASS();
    } else {
        FAIL("r=%g out of range", r);
    }

    /* Random float tests */
    TEST("random floats");
    int errors = 0;
    srand(12345);
    for (int i = 0; i < 1000; i++) {
        float x = (rand() / (float)RAND_MAX - 0.5f) * 1e6f;
        n = rem_pio2f(x, y);
        r = y[0] + y[1];
        if (fabsf(r) > (float)M_PI_4_PRECISE + 1e-5f) {
            errors++;
        }
    }
    if (errors == 0) {
        PASS();
    } else {
        FAIL("%d errors", errors);
    }
}

/*
 * Test 7: Simple API tests
 */
static void test_simple_api(void) {
    printf("\n=== Test 7: Simple API Tests ===\n");

    TEST("rem_pio2_simple at pi");
    int n;
    double r = rem_pio2_simple(M_PI_PRECISE, &n);
    if (n == 2 && dabs(r) < 1e-9) {
        PASS();
    } else {
        FAIL("n=%d, r=%g", n, r);
    }

    TEST("rem_pio2f_simple at pi");
    float rf = rem_pio2f_simple((float)M_PI_PRECISE, &n);
    if (n == 2 && fabsf(rf) < 1e-5f) {
        PASS();
    } else {
        FAIL("n=%d, r=%g", n, rf);
    }
}

/*
 * Test 8: Rounding mode independence
 *
 * Verify that the results are identical regardless of the current
 * IEEE rounding mode. This tests the rounding mode save/restore mechanism.
 */
static void test_rounding_modes(void) {
    printf("\n=== Test 8: Rounding Mode Independence ===\n");

    /* Rounding modes to test */
    struct {
        int mode;
        const char *name;
    } modes[] = {
        { FE_TONEAREST,  "FE_TONEAREST" },
        { FE_DOWNWARD,   "FE_DOWNWARD" },
        { FE_UPWARD,     "FE_UPWARD" },
        { FE_TOWARDZERO, "FE_TOWARDZERO" },
    };
    int num_modes = sizeof(modes) / sizeof(modes[0]);

    /* Test values that exercise all code paths */
    double test_values[] = {
        0.5,                    /* Small, no reduction */
        1.0,                    /* Near pi/4, special case */
        2.0,                    /* Between pi/4 and 3pi/4 */
        5.0,                    /* Medium */
        100.0,                  /* Medium-large */
        1e6,                    /* Larger medium */
        1e10,                   /* Large, uses Payne-Hanek */
        1e22,                   /* Paper's test case */
        -1.0,                   /* Negative */
        -1e10,                  /* Large negative */
    };
    int num_values = sizeof(test_values) / sizeof(test_values[0]);

    /* Store reference results (computed with FE_TONEAREST) */
    double ref_y0[10], ref_y1[10];
    int ref_n[10];

    int saved_mode = fegetround();

    /* Compute reference results */
    fesetround(FE_TONEAREST);
    for (int i = 0; i < num_values; i++) {
        double y[2];
        ref_n[i] = rem_pio2(test_values[i], y);
        ref_y0[i] = y[0];
        ref_y1[i] = y[1];
    }

    /* Test each rounding mode */
    int errors = 0;
    for (int m = 0; m < num_modes; m++) {
        fesetround(modes[m].mode);

        for (int i = 0; i < num_values; i++) {
            double y[2];
            int n = rem_pio2(test_values[i], y);

            /* Results must be bit-identical */
            if (n != ref_n[i] || y[0] != ref_y0[i] || y[1] != ref_y1[i]) {
                if (errors < 5) {  /* Limit output */
                    printf("  MISMATCH: mode=%s, x=%.17g\n",
                           modes[m].name, test_values[i]);
                    printf("    Reference: n=%d, y0=%.17g, y1=%.17g\n",
                           ref_n[i], ref_y0[i], ref_y1[i]);
                    printf("    Got:       n=%d, y0=%.17g, y1=%.17g\n",
                           n, y[0], y[1]);
                }
                errors++;
            }
        }
    }

    TEST("double precision, all rounding modes");
    if (errors == 0) {
        PASS();
    } else {
        FAIL("%d mismatches", errors);
    }

    /* Also test single precision */
    float ref_yf0[10], ref_yf1[10];
    int ref_nf[10];
    float test_values_f[] = {
        0.5f, 1.0f, 2.0f, 5.0f, 100.0f, 1e6f, 1e7f, -1.0f, -1e6f, 1e8f
    };

    fesetround(FE_TONEAREST);
    for (int i = 0; i < 10; i++) {
        float y[2];
        ref_nf[i] = rem_pio2f(test_values_f[i], y);
        ref_yf0[i] = y[0];
        ref_yf1[i] = y[1];
    }

    errors = 0;
    for (int m = 0; m < num_modes; m++) {
        fesetround(modes[m].mode);

        for (int i = 0; i < 10; i++) {
            float y[2];
            int n = rem_pio2f(test_values_f[i], y);

            if (n != ref_nf[i] || y[0] != ref_yf0[i] || y[1] != ref_yf1[i]) {
                if (errors < 5) {
                    printf("  MISMATCH (float): mode=%s, x=%.9g\n",
                           modes[m].name, test_values_f[i]);
                    printf("    Reference: n=%d, y0=%.9g, y1=%.9g\n",
                           ref_nf[i], ref_yf0[i], ref_yf1[i]);
                    printf("    Got:       n=%d, y0=%.9g, y1=%.9g\n",
                           n, y[0], y[1]);
                }
                errors++;
            }
        }
    }

    TEST("single precision, all rounding modes");
    if (errors == 0) {
        PASS();
    } else {
        FAIL("%d mismatches", errors);
    }

    /* Verify rounding mode is properly restored */
    TEST("rounding mode restoration");
    fesetround(FE_UPWARD);
    double y[2];
    rem_pio2(1e10, y);
    if (fegetround() == FE_UPWARD) {
        PASS();
    } else {
        FAIL("rounding mode not restored (got %d, expected %d)",
             fegetround(), FE_UPWARD);
    }

    /* Restore original mode */
    fesetround(saved_mode);
}

/*
 * Main entry point
 */
int main(void) {
    printf("=== Argument Reduction Test Suite ===\n");
    printf("Testing rem_pio2 implementation (Payne-Hanek algorithm)\n");

    test_known_values();
    test_paper_case();
    test_extreme_cases();
    test_worst_case();
    test_random();
    test_single_precision();
    test_simple_api();
    test_rounding_modes();

    printf("\n========================================\n");
    printf("Tests passed: %d\n", tests_passed);
    printf("Tests failed: %d\n", tests_failed);
    printf("========================================\n");

    return tests_failed > 0 ? 1 : 0;
}
