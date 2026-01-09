# Payne-Hanek Argument Reduction
Claude Code 2026

Precise argument reduction for trigonometric functions using the
Payne-Hanek algorithm. This library computes `x mod (pi/2)` with
extended precision for any finite IEEE 754 floating-point input.

## Overview

Computing `sin(x)` or `cos(x)` for large values of `x` requires first
reducing `x` to the range `[-pi/4, pi/4]`. Naive reduction using
`x - n * (pi/2)` loses precision for large `x` because `pi/2` cannot
be represented exactly in floating-point.

The Payne-Hanek algorithm solves this by using a pre-computed
representation of `2/pi` to over 1500 bits of precision, extracting
only the bits needed for any given input magnitude.

### Reference

K.C. Ng, "Argument Reduction for Huge Arguments: Good to the Last Bit"
(Sun Microsystems, 1992)

## Features

- **Full IEEE 754 support**: Handles the complete double and single
  precision ranges, including subnormals, infinity, and NaN
- **Extended precision output**: Returns `y[0] + y[1]` providing more
  precision than a single double can represent
- **Rounding mode independence**: Produces identical results regardless
  of the IEEE rounding mode (FE_TONEAREST, FE_DOWNWARD, etc.)
- **Three code paths optimized by magnitude**:
  - Small: `|x| < pi/4` - no reduction needed
  - Medium: `|x| < 2^20 * pi/2` - extended-precision subtraction
  - Large: full Payne-Hanek algorithm

## API

### Double Precision

```c
#include "rem_pio2.h"

// Full API with extended precision output
int rem_pio2(double x, double y[2]);

// Simple API returning just the reduced argument
double rem_pio2_simple(double x, int *quadrant);
```

The return value `n` is `k mod 4` where `x = k * (pi/2) + r`.
The reduced argument `r = y[0] + y[1]` satisfies `|r| <= pi/4`.

Use `n` to determine the quadrant for computing sin/cos:

| n | sin(x)  | cos(x)  |
|---|---------|---------|
| 0 | sin(r)  | cos(r)  |
| 1 | cos(r)  | -sin(r) |
| 2 | -sin(r) | -cos(r) |
| 3 | -cos(r) | sin(r)  |

### Single Precision

```c
int rem_pio2f(float x, float y[2]);
float rem_pio2f_simple(float x, int *quadrant);
```

## Building

```bash
make          # Build library and tests
make test     # Run test suite
make clean    # Remove build artifacts
```

### Build Targets

- `make all` - Build `librem_pio2.a` static library and test binary
- `make test` - Run the comprehensive test suite
- `make debug` - Build with debug symbols and no optimization
- `make release` - Build with `-O3` and native architecture optimizations
- `make install` - Install to `/usr/local` (or `PREFIX=/path make install`)

### Requirements

- C99-compatible compiler (gcc, clang)
- Python 3 with mpmath (only for regenerating the constant table)

## Example Usage

```c
#include <stdio.h>
#include <math.h>
#include "rem_pio2.h"

int main(void) {
    double x = 1e22;  // The paper's famous test case
    double y[2];

    int n = rem_pio2(x, y);
    double r = y[0] + y[1];

    // Compute sin(x) using the reduced argument
    double sin_r = sin(r);
    double cos_r = cos(r);
    double sin_x, cos_x;

    switch (n & 3) {
    case 0: sin_x = sin_r;  cos_x = cos_r;  break;
    case 1: sin_x = cos_r;  cos_x = -sin_r; break;
    case 2: sin_x = -sin_r; cos_x = -cos_r; break;
    case 3: sin_x = -cos_r; cos_x = sin_r;  break;
    }

    printf("sin(10^22) = %.17g\n", sin_x);
    printf("cos(10^22) = %.17g\n", cos_x);
    // Expected: sin(10^22) = -0.8522008497671888
    //           cos(10^22) =  0.5232147853951389

    return 0;
}
```

Compile with:
```bash
gcc -O2 example.c -L. -lrem_pio2 -lm -o example
```

## Files

| File | Description |
|------|-------------|
| `rem_pio2.h` | Public API header |
| `rem_pio2.c` | Double precision implementation |
| `rem_pio2f.c` | Single precision implementation |
| `rem_pio2_common.h` | Internal IEEE 754 bit manipulation helpers |
| `fenv_access.h` | Portable FP environment pragma (see below) |
| `two_over_pi.h` | Pre-computed 2/pi constant (1584 bits) |
| `generate_table.py` | Script to regenerate the constant table |
| `test_rem_pio2.c` | Comprehensive test suite |
| `Makefile` | Build system |

## Testing

The test suite validates:

1. **Known values** - Exact multiples of pi/2
2. **Paper's test case** - `x = 10^22` producing `sin(x) = -0.852...`
3. **Extreme cases** - Near-maximum doubles, subnormals, infinity, NaN
4. **Worst-case inputs** - Values from Kahan's exhaustive search
5. **Random testing** - 10,000 random values across all magnitude ranges
6. **Single precision** - Parallel tests for float
7. **Simple API** - Wrapper function validation
8. **Rounding modes** - Bit-identical results across all IEEE modes

Run with `make test`:
```
=== Argument Reduction Test Suite ===
Testing rem_pio2 implementation (Payne-Hanek algorithm)

=== Test 1: Known Value Tests ===
  Testing zero... PASSED
  Testing pi/4... PASSED
  ...

Tests passed: 28
Tests failed: 0
```

## Regenerating Constants

The `two_over_pi.h` file contains pre-computed constants generated with
500 decimal digits of precision. To regenerate:

```bash
pip install mpmath
make generate
```

To verify the generated values:
```bash
make verify
```

## Implementation Notes

### Algorithm

For large arguments, the Payne-Hanek algorithm:

1. Extracts the relevant bits of the pre-computed `2/pi` based on the
   exponent of `x`
2. Multiplies `x` by these bits using multi-precision integer arithmetic
3. Extracts the integer part `k` (giving the quadrant) and fractional
   part `f`
4. Multiplies `f` by `pi/2` to get the reduced argument `r`

### Precision

The `2/pi` table contains 66 entries of 24 bits each, covering 1584 bits
after the binary point. This is sufficient for the full IEEE double
exponent range (up to 2^1023).

The output `y[0] + y[1]` provides approximately 106 bits of precision,
which is important for computing sin/cos with full double accuracy.

### Rounding Mode Independence

The implementation saves the current IEEE rounding mode at entry, forces
`FE_TONEAREST` for all internal arithmetic, and restores the original
mode before returning. This ensures consistent results regardless of the
caller's rounding mode setting.

## Compiler Compatibility

### Floating-Point Environment Access

This library manipulates the IEEE floating-point environment (rounding
modes) and requires the compiler to respect these operations. The C99
standard provides `#pragma STDC FENV_ACCESS ON` for this purpose, but
compiler support varies.

**Clang**: Full support for `STDC FENV_ACCESS`.

**GCC**: Does not support the pragma (warns "ignoring #pragma STDC
FENV_ACCESS"). The library works around this via `fenv_access.h`, which:

1. Suppresses the unknown pragma warning
2. Adds `#pragma GCC optimize ("no-fast-math")` to prevent unsafe
   floating-point optimizations

This means the library is safe to use even if your project compiles with
`-ffast-math` - GCC will disable fast-math optimizations for the library
code only.

### The GCC_USE_FAST_MATH Option

If you need to disable the automatic `no-fast-math` protection (e.g.,
for benchmarking or if you've verified correctness in your specific use
case), define `GCC_USE_FAST_MATH`:

```bash
make CFLAGS="-O2 -DGCC_USE_FAST_MATH -ffast-math" all
```

**Warning**: This combination may cause incorrect results. Test results
with GCC 14.2.0:

| Build flags | Result |
|-------------|--------|
| (default) | 29/29 tests pass |
| `-ffast-math` | 29/29 tests pass (protected) |
| `-ffast-math -fno-finite-math-only` | 29/29 tests pass (protected) |
| `-DGCC_USE_FAST_MATH` | 29/29 tests pass |
| `-DGCC_USE_FAST_MATH -ffast-math` | 26/29 tests pass |
| `-DGCC_USE_FAST_MATH -ffast-math -fno-finite-math-only` | 29/29 tests pass |

The failures with `-DGCC_USE_FAST_MATH -ffast-math` are in NaN/infinity
handling, because `-ffast-math` implies `-ffinite-math-only`. If your
application never passes NaN or infinity to these functions, this
combination may be acceptable.

For developers who want fast-math optimizations throughout their code
including this library, `-DGCC_USE_FAST_MATH -ffast-math -fno-finite-math-only`
passes all tests with GCC 14.2.0. This combination enables most fast-math
optimizations while preserving correct NaN/infinity handling.

### Clang and Fast-Math

Clang is stricter than GCC: it refuses to compile code that uses both
`FENV_ACCESS ON` and `-ffast-math`:

```
error: '#pragma STDC FENV_ACCESS ON' is illegal when precise is disabled
```

However, you can enable individual fast-math optimizations that are
compatible with `FENV_ACCESS`. Tested with Clang 19.1.7:

| Flag | Compatible |
|------|------------|
| `-ffp-contract=fast` | Yes |
| `-fno-trapping-math` | Yes |
| `-fassociative-math` | Yes |
| `-fno-math-errno` | Yes |
| `-fno-signed-zeros` | No |
| `-freciprocal-math` | No |

Recommended Clang fast-math combination:

```bash
make CC=clang CFLAGS="-O2 -ffp-contract=fast -fno-trapping-math \
    -fassociative-math -fno-math-errno"
```

This enables FMA folding, skips trap checks, allows reassociation, and
avoids errno overhead - while preserving correct `FENV_ACCESS` semantics.

## License

This implementation is based on algorithms from fdlibm and musl libc.
See individual source files for specific attribution.

## Acknowledgments

- K.C. Ng for the original Payne-Hanek implementation and paper
- The fdlibm and musl libc projects for reference implementations
- Claude (Anthropic) authored this code.
