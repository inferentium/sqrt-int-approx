/*
 * sqrt_int.c -- approximation of the single-precision (IEEE 754 binary32)
 * floating-point square root with integer arithmetic only.
 *
 * Reference implementation accompanying the article
 *   M. Sitek, E. Deelman, P. Gepner, L. Moroz, M. Wegrzyn, G. Nowakowski,
 *   "Approximation of the Floating-Point Square Root with Integer Arithmetic".
 *
 * The functions accept normalised positive arguments only; zero, subnormal
 * numbers, infinities and NaNs are not handled and, if required, have to be
 * filtered by an additional check before the call.
 *
 * All variables that hold the bit pattern of the argument or an exponent field
 * are of the unsigned type uint32_t: with a signed int, the sum
 * i_exp + 0x3f800000 overflows for every argument x >= 4.  Only the polynomial
 * part, whose coefficients may be negative, is evaluated in signed arithmetic
 * (int32_t/int64_t).
 *
 * SPDX-License-Identifier: MIT
 */

#include <stdint.h>
#include <string.h>

#include "sqrt_int.h"

/* ------------------------------------------------------------------------ */
/* SQRT_P2_2i: one quadratic polynomial on each of the intervals [1,2) and   */
/* [2,4) (Algorithm 1 in the article).                                        */
/* ------------------------------------------------------------------------ */
float SQRT_P2_2i(float x)
{
    uint32_t i, i_mx, i_exp;
    float y;

    memcpy(&i, &x, sizeof i);
    i_exp = i & 0x7f800000u;
    i_mx  = i & 0x00ffffffu;

    if (i_mx >= 0x00800000u) {          /* [1, 2) */
        i = 5280311 - (int32_t)((606231 * (int64_t)i_mx) >> 23);
        i = -4668672 + (int32_t)((i * (int64_t)i_mx) >> 23);
    } else {                            /* [2, 4) */
        i = 5752813 - (int32_t)((857343 * (int64_t)i_mx) >> 23);
        i = 3482322 + (int32_t)((i * (int64_t)i_mx) >> 23);
    }

    i_exp = (i_exp + 0x3f800000u) >> 1;
    i_exp = i_exp & 0x7f800000u;
    i = i | i_exp;

    memcpy(&y, &i, sizeof y);
    return y;
}

/* ------------------------------------------------------------------------ */
/* SQRT_P2_8i_neq: eight non-equal (geometric) subintervals, four in [1,2)   */
/* and four in [2,4) (Algorithm 2 in the article).                            */
/* ------------------------------------------------------------------------ */
static const int32_t neq_k0[8] = {
    -5104762, -4807548, -4483435, -4129986, 3474795, 3485595, 3525015, 3607218
};
static const int32_t neq_k1[8] = {
    6024011, 5524042, 5065569, 4645147, 5919451, 5807466, 5617954, 5377223
};
static const int32_t neq_k2[8] = {
    -919163, -708771, -546537, -421438, -1299893, -1002354, -772921, -596003
};

float SQRT_P2_8i_neq(float x)
{
    uint32_t i, j, i_mx, i_exp;
    const uint32_t s = 23;
    float y;

    memcpy(&i, &x, sizeof i);
    i_exp = i & 0x7f800000u;
    i_mx  = i & 0x00ffffffu;

    if (i_mx >= 0x00800000u) {          /* [1, 2) */
        i_exp = (i_exp + 0x3f800000u) >> 1;
        if (i_mx >= 0x00b504f3u) {
            j = (i_mx >= 0x00d744fdu) ? 3 : 2;
        } else {
            j = (i_mx >= 0x009837f0u) ? 1 : 0;
        }
    } else {                            /* [2, 4) */
        i_exp = (i_exp + 0x3f000000u) >> 1;
        if (i_mx >= 0x003504f3u) {
            j = (i_mx >= 0x005744fdu) ? 7 : 6;
        } else {
            j = (i_mx >= 0x001837f0u) ? 5 : 4;
        }
    }

    i = neq_k1[j] + (int32_t)((neq_k2[j] * (int64_t)i_mx) >> s);
    i = neq_k0[j] + (int32_t)((i * (int64_t)i_mx) >> s);
    i = i_exp | i;

    memcpy(&y, &i, sizeof y);
    return y;
}

/* ------------------------------------------------------------------------ */
/* SQRT_P2_8i_eq: eight equal subintervals; the subinterval index is given   */
/* by the leading bits of the mantissa (Algorithm 3 in the article).          */
/* ------------------------------------------------------------------------ */
static const int32_t eq_K0[8] = {
    3474933, 3494031, 3543843, 3620683, -5064345, -4708994, -4385630, -4086846
};
static const int32_t eq_K1[8] = {
    5911587, 5755208, 5553330, 5346755, 5948933, 5375819, 4942288, 4599442
};
static const int32_t eq_K2[8] = {
    -1250736, -923677, -718064, -578908, -884405, -653137, -507747, -409354
};

float SQRT_P2_8i_eq(float x)
{
    uint32_t i, i_exp, i_m, j;
    float y;

    memcpy(&i, &x, sizeof i);
    i_exp = i & 0x7f800000u;
    i_m   = i & 0x00ffffffu;
    j     = i_m >> 21;

    i = (int32_t)((i_m * (int64_t)eq_K2[j]) >> 23) + eq_K1[j];
    i = (int32_t)((i_m * (int64_t)i) >> 23) + eq_K0[j];

    i_exp = (i_exp + 0x3f800000u) >> 1;
    i_exp = i_exp & 0x7f800000u;
    i |= i_exp;

    memcpy(&y, &i, sizeof y);
    return y;
}

/* ------------------------------------------------------------------------ */
/* SQRT_P2_96i_eq: 96 equal subintervals, with a halved step on [1,1.5) and  */
/* [2,3) (Algorithm 4 in the article).  Coefficients are scaled by 2^28.      */
/* Table layout: entries 0..47 cover [2,4), entries 48..95 cover [1,2).       */
/* ------------------------------------------------------------------------ */
static const int32_t q_k0[96] = {
    111189625, 111189890, 111190898, 111193078, 111196811, 111202434,
    111210244, 111220505, 111233447, 111249271, 111268154, 111290250,
    111315689, 111344585, 111377034, 111413118, 111452902, 111496443,
    111543782, 111594953, 111649981, 111708881, 111771661, 111838324,
    111908865, 111983277, 112061543, 112143647, 112229565, 112319272,
    112412741, 112509939, 112661784, 112878113, 113108701, 113353215,
    113611312, 113882634, 114166819, 114463504, 114772320, 115092908,
    115424903, 115767953, 116121705, 116485816, 116859952, 117243781,
    -167381493, -166601089, -165826621, -165057952, -164294960, -163537516,
    -162785506, -162038808, -161297318, -160560922, -159829522, -159103014,
    -158381303, -157664296, -156951898, -156244024, -155540590, -154841513,
    -154146712, -153456109, -152769630, -152087203, -151408753, -150734216,
    -150063523, -149396610, -148733409, -148073865, -147417916, -146765503,
    -146116571, -145471064, -144512038, -143240838, -141982418, -140736404,
    -139502432, -138280161, -137069265, -135869430, -134680361, -133501771,
    -132333386, -131174953, -130026213, -128886932, -127756880, -126635831
};
static const int32_t q_k1[96] = {
    189809369, 189776002, 189711733, 189618835, 189499442, 189355525,
    189188908, 189001281, 188794206, 188569133, 188327407, 188070277,
    187798902, 187514359, 187217651, 186909710, 186591406, 186263546,
    185926884, 185582124, 185229921, 184870887, 184505594, 184134574,
    183758327, 183377317, 182991982, 182602728, 182209936, 181813964,
    181415143, 181013788, 180409867, 179595299, 178775287, 177951522,
    177125485, 176298478, 175471642, 174645977, 173822362, 173001562,
    172184250, 171371009, 170562350, 169758715, 168960485, 168167991,
    200547561, 199010692, 197508623, 196040060, 194603779, 193198609,
    191823447, 190477238, 189158982, 187867722, 186602551, 185362602,
    184147047, 182955098, 181785999, 180639029, 179513500, 178408752,
    177324153, 176259097, 175213005, 174185321, 173175510, 172183062,
    171207483, 170248302, 169305063, 168377331, 167464685, 166566720,
    165683048, 164813292, 163537020, 161876542, 160265639, 158701895,
    157183050, 155706998, 154271765, 152875504, 151516482, 150193074,
    148903750, 147647071, 146421684, 145226310, 144059743, 142920846
};
static const int32_t q_k2[96] = {
    -46903876, -45833809, -44803820, -43811839, -42855930, -41934284,
    -41045206, -40187107, -39358496, -38557974, -37784226, -37036014,
    -36312175, -35611611, -34933287, -34276227, -33639511, -33022266,
    -32423669, -31842941, -31279343, -30732178, -30200781, -29684524,
    -29182809, -28695070, -28220767, -27759389, -27310446, -26873476,
    -26448035, -26033702, -25433203, -24666351, -23937277, -23243425,
    -22582458, -21952235, -21350790, -20776317, -20227151, -19701760,
    -19198726, -18716741, -18254590, -17811151, -17385379, -16976304,
    -33166049, -32409397, -31681084, -30979648, -30303719, -29652017,
    -29023343, -28416576, -27830659, -27264605, -26717482, -26188417,
    -25676585, -25181211, -24701564, -24236953, -23786726, -23350268,
    -22926996, -22516359, -22117836, -21730931, -21355177, -20990128,
    -20635362, -20290478, -19955096, -19628852, -19311402, -19002417,
    -18701585, -18408607, -17983990, -17441744, -16926211, -16435583,
    -15968209, -15522574, -15097289, -14691074, -14302756, -13931248,
    -13575550, -13234734, -12907945, -12594386, -12293319, -12004060
};

float SQRT_P2_96i_eq(float x)
{
    uint32_t i, j, jj, j3, i_mx, i_exp;
    const uint32_t s = 23;
    float y;

    memcpy(&i, &x, sizeof i);
    i_exp = i & 0x7f800000u;
    i_mx  = i & 0x00ffffffu;
    j  = i_mx >> 18;
    jj = i_mx >> 17;

    if (i_mx >= 0x00800000u) {          /* [1, 2) */
        i_exp = (i_exp + 0x3f800000u) >> 1;
        j3 = (j < 48) ? jj - 16 : j + 32;
    } else {                            /* [2, 4) */
        i_exp = (i_exp + 0x3f000000u) >> 1;
        j3 = (j < 16) ? jj : j + 16;
    }

    i = q_k1[j3] + (int32_t)((q_k2[j3] * (int64_t)i_mx) >> s);
    i = q_k0[j3] + (int32_t)((i * (int64_t)i_mx) >> s);
    i = i >> 5;
    i = i_exp | i;

    memcpy(&y, &i, sizeof y);
    return y;
}

/* ------------------------------------------------------------------------ */
/* SQRT_P2_2h: half-precision (IEEE 754 binary16) analogue of SQRT_P2_2i,    */
/* one quadratic polynomial on each of the intervals [1,2) and [2,4).        */
/* The argument and the result are passed as 16-bit bit patterns, so that    */
/* the function does not depend on compiler support for a half type.         */
/* ------------------------------------------------------------------------ */
uint16_t SQRT_P2_2h_bits(uint16_t x)
{
    uint16_t i, i_mx, i_exp;
    const unsigned s = 10;

    i = x;
    i_exp = i & 0x7c00u;
    i_mx  = i & 0x07ffu;

    if (i_mx >= 0x0400u) {              /* [1, 2) */
        i_exp = (uint16_t)((i_exp + 0x3c00u) >> 1);
        i = (uint16_t)(645 - (int32_t)((74 * (int32_t)i_mx) >> s));
        i = (uint16_t)(-570 + (int32_t)((i * (int32_t)i_mx) >> s));
    } else {                            /* [2, 4) */
        i_exp = (uint16_t)((i_exp + 0x3800u) >> 1);
        i = (uint16_t)(702 - (int32_t)((105 * (int32_t)i_mx) >> s));
        i = (uint16_t)(425 + (int32_t)((i * (int32_t)i_mx) >> s));
    }

    return (uint16_t)(i_exp | i);
}

#ifdef SQRT_INT_WITH_FLOAT16
_Float16 SQRT_P2_2h(_Float16 x)
{
    uint16_t b;
    _Float16 y;

    memcpy(&b, &x, sizeof b);
    b = SQRT_P2_2h_bits(b);
    memcpy(&y, &b, sizeof y);
    return y;
}
#endif
