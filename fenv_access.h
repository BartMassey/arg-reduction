/*
 * fenv_access.h - Portable floating-point environment access pragma
 *
 * This header informs the compiler that the code accesses the floating-point
 * environment (rounding modes, exception flags). Include this once at the top
 * of any translation unit that manipulates FP environment settings.
 *
 * GCC doesn't support STDC FENV_ACCESS, so we:
 *   1. Suppress the unknown pragma warning
 *   2. Force no-fast-math to prevent unsafe FP optimizations
 *
 * Define GCC_USE_FAST_MATH to disable the no-fast-math override. This may
 * result in incorrect behavior if the code is compiled with -ffast-math.
 */

#ifndef FENV_ACCESS_H
#define FENV_ACCESS_H

#if defined(__GNUC__) && !defined(__clang__)
  #ifndef GCC_USE_FAST_MATH
    /* GCC: disable fast-math optimizations that would break FP environment access */
    #pragma GCC optimize ("no-fast-math")
  #endif
  #pragma GCC diagnostic push
  #pragma GCC diagnostic ignored "-Wunknown-pragmas"
#endif

#pragma STDC FENV_ACCESS ON

#if defined(__GNUC__) && !defined(__clang__)
  #pragma GCC diagnostic pop
#endif

#endif /* FENV_ACCESS_H */
