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
 * With the option --all, every normalised positive single-precision number
 * is tested instead of the range [1, 4).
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
    return 0;
}
