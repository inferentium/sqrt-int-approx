/*
 * sqrt_int.h -- integer-only approximations of the single-precision
 * floating-point square root.
 *
 * SPDX-License-Identifier: MIT
 */
#ifndef SQRT_INT_H
#define SQRT_INT_H

#ifdef __cplusplus
extern "C" {
#endif

/* Arguments must be normalised positive single-precision numbers. */
float SQRT_P2_2i(float x);      /* 2 subintervals,  about 10.6 correct bits */
float SQRT_P2_8i_neq(float x);  /* 8 non-equal subintervals, about 16.6 bits */
float SQRT_P2_8i_eq(float x);   /* 8 equal subintervals, about 15.5 bits     */
float SQRT_P2_96i_eq(float x);  /* 96 equal subintervals, about 23.8 bits    */

#ifdef __cplusplus
}
#endif

#endif /* SQRT_INT_H */
