/*
 * sqrt_int.h -- integer-only approximations of the single-precision
 * floating-point square root.
 *
 * SPDX-License-Identifier: MIT
 */
#ifndef SQRT_INT_H
#define SQRT_INT_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Arguments must be normalised positive single-precision numbers. */
float SQRT_P2_2i(float x);      /* 2 subintervals,  about 10.6 correct bits */
float SQRT_P2_8i_neq(float x);  /* 8 non-equal subintervals, about 16.6 bits */
float SQRT_P2_8i_eq(float x);   /* 8 equal subintervals, about 15.5 bits     */
float SQRT_P2_96i_eq(float x);  /* 96 equal subintervals, about 23.8 bits    */

/* Half precision (binary16), arguments and results as 16-bit bit patterns. */
uint16_t SQRT_P2_2h_bits(uint16_t x);   /* 2 subintervals, about 8.8 bits */

/* Optional wrapper for compilers that provide the _Float16 type (e.g. GCC 12
   or later on x86-64 and AArch64); compiled only when SQRT_INT_WITH_FLOAT16
   is defined, e.g. cc -DSQRT_INT_WITH_FLOAT16 ... */
#ifdef SQRT_INT_WITH_FLOAT16
_Float16 SQRT_P2_2h(_Float16 x);
#endif

#ifdef __cplusplus
}
#endif

#endif /* SQRT_INT_H */
