# Approximation of the floating-point square root with integer arithmetic

This repository contains the reference C implementation of the square-root
approximation algorithms described in the article

> M. Sitek, E. Deelman, P. Gepner, L. Moroz, M. Wegrzyn, G. Nowakowski,
> *Approximation of the Floating-Point Square Root with Integer Arithmetic*
> (submitted).

The algorithms compute an approximation of $\sqrt{x}$ for IEEE 754
single-precision (binary32) arguments, with one variant for half-precision
(binary16) arguments, by means of integer operations only:
integer additions and multiplications, bit shifts and bit masking. No
floating-point unit is required, which makes the code suitable both for
microcontrollers without a floating-point unit and for FPGAs, where the same
C functions can be mapped to hardware by a high-level synthesis tool.

## Method in brief

The bit pattern of the argument is reinterpreted as an unsigned 32-bit
integer, from which the exponent and the mantissa are extracted by masking.
The exponent of the result is obtained by an integer addition and a shift,
whereas the mantissa is approximated on the intervals $[1,2)$ and $[2,4)$ by
piecewise quadratic polynomials evaluated with the Horner scheme in integer
arithmetic. The polynomial coefficients were computed with the Sollya tool
as minimax approximations in the sense of the relative error on each
subinterval, scaled by a power of two and rounded to the nearest integer.

## Functions

| Function          | Subintervals                 | $\sigma_{\min}$ | $\sigma_{\max}$ | RMSD          | Correct bits |
|-------------------|------------------------------|-----------------|-----------------|---------------|--------------|
| `SQRT_P2_2i`      | 2                            | $-6.4483\cdot10^{-4}$ | $6.4477\cdot10^{-4}$ | $4.4921\cdot10^{-4}$ | 10.60 |
| `SQRT_P2_8i_neq`  | 8, non-equal (geometric)     | $-1.0303\cdot10^{-5}$ | $1.0362\cdot10^{-5}$ | $7.0811\cdot10^{-6}$ | 16.56 |
| `SQRT_P2_8i_eq`   | 8, equal                     | $-2.1803\cdot10^{-5}$ | $2.1815\cdot10^{-5}$ | $9.1025\cdot10^{-6}$ | 15.48 |
| `SQRT_P2_96i_eq`  | 96, equal (halved step on $[1,1.5)$ and $[2,3)$) | $-6.8130\cdot10^{-8}$ | $7.0004\cdot10^{-8}$ | $2.5658\cdot10^{-8}$ | 23.77 |
| `SQRT_P2_2h_bits` | 2 (half precision, binary16) | $-1.3536\cdot10^{-3}$ | $2.2916\cdot10^{-3}$ | $7.9958\cdot10^{-4}$ | 8.77 |

The relative error is defined as $\sigma = (y-\sqrt{x})/\sqrt{x}$, where $y$
is the result of the algorithm and the reference $\sqrt{x}$ is computed in
double precision; the number of correct bits is $-\log_2 \max|\sigma|$. The
values above were obtained by exhaustive testing over all $2^{24}$
single-precision numbers in $[1,4)$ and, for the half-precision variant, over
all $2^{11}$ binary16 numbers in $[1,4)$. Since the algorithms use integer
operations only, their results are bit-exact and do not depend on the
processor on which the tests are run.

## Building and testing

A C99 compiler and the standard mathematical library are required.

```sh
make test       # exhaustive test over all single-precision numbers in [1, 4)
make test-all   # exhaustive test over all normalised positive numbers
```

The source files can also be compiled directly:

```sh
cc -O2 -std=c99 -o test_exhaustive tests/test_exhaustive.c src/sqrt_int.c -lm
./test_exhaustive
```

## Usage

```c
#include "sqrt_int.h"

float y = SQRT_P2_8i_neq(2.0f);   /* approximately 1.41421 */

/* half precision: argument and result as binary16 bit patterns */
uint16_t h = SQRT_P2_2h_bits(0x4000);   /* 0x4000 = 2.0, result about 1.414 */
```

For compilers that provide the `_Float16` type (e.g. GCC 12 or later on
x86-64 and AArch64), a wrapper `_Float16 SQRT_P2_2h(_Float16 x)` is compiled
when the macro `SQRT_INT_WITH_FLOAT16` is defined.

## Limitations

- Only normalised positive arguments are accepted. Zero, subnormal numbers,
  infinities and NaNs are not handled and, if required, have to be filtered
  by an additional check before the call.
- For the half-precision variant the mask `0x07ff` extracts the mantissa
  together with the least significant bit of the exponent, in the same way as
  the mask `0x00ffffff` in the single-precision variants.
- The results are not correctly rounded in the sense of IEEE 754; the
  accuracy is selected by the choice of the function.
- The products of the mantissa and the coefficients are computed in 64-bit
  arithmetic (`int64_t`). Cores with a $32\times32\rightarrow64$-bit multiply
  instruction execute each product in a single instruction, whereas on cores
  without it (e.g. ARM Cortex-M0/M0+) each product is expanded by the
  compiler into several 32-bit multiplications or a library call.
- All variables that hold the bit pattern of the argument or an exponent
  field are of the unsigned type `uint32_t`; with a signed `int`, the sum
  `i_exp + 0x3f800000` overflows for every argument $x \geq 4$.

## Repository structure

```
src/sqrt_int.h          declarations of the functions
src/sqrt_int.c          implementation with the coefficient tables
tests/test_exhaustive.c exhaustive error test
Makefile                build and test targets
CITATION.cff            citation metadata
LICENSE                 MIT licence
```

## Citation

If this code is used in academic work, citation of the article given above is
requested; the metadata are provided in `CITATION.cff`.

## Licence

The code is distributed under the MIT licence (see `LICENSE`).
