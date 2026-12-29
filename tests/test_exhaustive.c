/*
 * test_exhaustive.c -- exhaustive verification of the relative errors of the
 * integer-only square-root approximations in src/sqrt_int.c.
 *
 * For every single-precision number x in [1, 4) (all 2^24 values) the relative
 * error sigma = (y - sqrt(x)) / sqrt(x) is computed, where y is the result of
 * the algorithm and the reference sqrt(x) is evaluated in double precision.
 * The program reports sigma_min, sigma_max, the root mean square deviation
 * (RMSD) of sigma and the number of correct bits, -log2(max|sigma|).
 *
 * The half-precision function SQRT_P2_2h_bits is tested in the same way over
 * all 2^11 binary16 numbers in [1, 4); its result is decoded exactly from the
 * 16-bit pattern, so no compiler support for a half type is required.
 *
 * With the option --all, every normalised positive number of the respective
 * format is tested instead of the range [1, 4).
 *
 * SPDX-License-Identifier: MIT
 */

#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "../src/sqrt_int.h"

typedef float (*sqrt_fn)(float);

static void test(const char *name, sqrt_fn f, uint32_t first, uint32_t last)
{
    double smin = 0.0, smax = 0.0, sum2 = 0.0;
    uint64_t n = 0;
    uint32_t b;

    for (b = first; b <= last; ++b) {
        float x, y;
        double r, sigma;
        memcpy(&x, &b, sizeof x);
        y = f(x);
        r = sqrt((double)x);
        sigma = ((double)y - r) / r;
        if (n == 0 || sigma < smin) smin = sigma;
        if (n == 0 || sigma > smax) smax = sigma;
        sum2 += sigma * sigma;
        ++n;
    }
    {
        double amax = fabs(smin) > fabs(smax) ? fabs(smin) : fabs(smax);
        printf("%-16s %12.4e %12.4e %12.4e %8.2f %12llu\n", name, smin, smax,
               sqrt(sum2 / (double)n), -log2(amax), (unsigned long long)n);
    }
}

/* exact value of a normalised positive binary16 number */
static double half_to_double(uint16_t h)
{
    int e = (h >> 10) & 0x1f;
    int m = h & 0x3ff;
    return ldexp(1.0 + m / 1024.0, e - 15);
}

static void test_half(uint16_t first, uint16_t last)
{
    double smin = 0.0, smax = 0.0, sum2 = 0.0, amax;
    uint64_t n = 0;
    uint32_t b;

    for (b = first; b <= last; ++b) {
        double x = half_to_double((uint16_t)b);
        double y = half_to_double(SQRT_P2_2h_bits((uint16_t)b));
        double r = sqrt(x);
        double sigma = (y - r) / r;
        if (n == 0 || sigma < smin) smin = sigma;
        if (n == 0 || sigma > smax) smax = sigma;
        sum2 += sigma * sigma;
        ++n;
    }
    amax = fabs(smin) > fabs(smax) ? fabs(smin) : fabs(smax);
    printf("%-16s %12.4e %12.4e %12.4e %8.2f %12llu\n", "SQRT_P2_2h", smin,
           smax, sqrt(sum2 / (double)n), -log2(amax), (unsigned long long)n);
}

int main(int argc, char **argv)
{
    int all = (argc > 1 && strcmp(argv[1], "--all") == 0);
    uint32_t first = all ? 0x00800000u : 0x3f800000u;  /* smallest normal / 1.0 */
    uint32_t last  = all ? 0x7f7fffffu : 0x407fffffu;  /* largest normal / 4-ulp */

    printf("Range: %s\n", all ? "all normalised positive numbers" : "[1, 4)");
    printf("%-16s %12s %12s %12s %8s %12s\n", "function", "sigma_min",
           "sigma_max", "RMSD", "bits", "tested");
    test("SQRT_P2_2i", SQRT_P2_2i, first, last);
    test("SQRT_P2_8i_neq", SQRT_P2_8i_neq, first, last);
    test("SQRT_P2_8i_eq", SQRT_P2_8i_eq, first, last);
    test("SQRT_P2_96i_eq", SQRT_P2_96i_eq, first, last);
    /* binary16: smallest normal 0x0400, largest normal 0x7bff; [1, 4) = 0x3c00..0x43ff */
    test_half(all ? 0x0400u : 0x3c00u, all ? 0x7bffu : 0x43ffu);
    return 0;
}
