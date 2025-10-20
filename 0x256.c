/* File: 0x256.c
 * Author: INSERT NAME
 * Date: 2025-10-20
 *
 * Description:
 *   This program reads a user-provided RGB color (hexadecimal RRGGBB) and finds
 *   the closest color in the XTerm 256-color palette using the perceptually
 *   accurate CIEDE2000 color difference formula.
 *   It converts RGB to CIE lab, precomputes Lab values for the palette, and
 *   compares colors with ΔE (CIEDE2000) to determine perceptual closeness.
 * 
 * Usage:
 *   Compile: gcc -std=c99 -O3 -march=native -mtune=native -ffast-math \
 *            -funroll-loops -fomit-frame-pointer -flto -fno-math-errno \
 *            -fstrict-aliasing -Wall -Wextra -Wpedantic 0x256.portable.c -lm \
 *            -o 0x256
 *   Run: ./0x256
 * 
 * Notes:
 *   - Uses ANSI C99 features (cbrtf, math.h functions).
 *   - Works with XTerm 256-color specification.
 */

#include <stdio.h>
#include <string.h>
#include <ctype.h>
#include <stdint.h>
#include <math.h>

#define PI          3.14159265f
#define TWO_PI      (2.0f * PI)
#define RAD2DEG     57.2957795f

/* Common angles (radians) used in the CIEDE2000 hue rotation formula */
#define DEG6        0.10471976f /* 6° */
#define DEG30       0.52359878f /* 30° */
#define DEG63       1.09955743f /* 63° */

/* 25^7: Used for chroma non-uniformity correction factor. */
#define C7_FACTOR   6103515625.0f

static uint8_t palette[256][3]; /* XTerm RGB palette (256 colors) */

/* LabColor stores CIE Lab color space representation:
 *   - L = Lightness (0 = black, 100 = white)
 *   - a = green-red axis
 *   - b = blue-yellow axis
 *   - C: = chroma (color intensity = sqrt(a^2 + b^2))
 */
typedef struct {
    float L, a, b;
    float C;
} LabColor;

/* xterm_lab holds precomputed Lab values for all palette colors, which is
 * crucial for fast color comparison using CIEDE2000. */
static LabColor xterm_lab[256];

/* Convert RGB to Lab (includes gamma correction and RGB --> XYZ --> Lab). */
static void rgb_to_lab(uint8_t r, uint8_t g, uint8_t b,
                       float *L, float *a, float *lab_b) {
    float R, G, B, x, y, z, xr, yr, zr, fx, fy, fz;
    const float eps = 0.008856f, k = 7.787f, c = 16.0f / 116.0f;

    /* 1. Normalize RGB to [0,1] */
    R = r / 255.0f;
    G = g / 255.0f;
    B = b / 255.0f;

    /* 2. Linearize sRGB via gamma correction before RGB --> XYZ conversion. */
    R = (R > 0.04045f) ? powf((R + 0.055f) / 1.055f, 2.4f) : (R / 12.92f);
    G = (G > 0.04045f) ? powf((G + 0.055f) / 1.055f, 2.4f) : (G / 12.92f);
    B = (B > 0.04045f) ? powf((B + 0.055f) / 1.055f, 2.4f) : (B / 12.92f);

    /* 3. Convert RGB to XYZ space using standard matrix. */
    x = 41.24f*R + 35.76f*G + 18.05f*B;
    y = 21.26f*R + 71.52f*G +  7.22f*B;
    z =  1.93f*R + 11.92f*G + 95.05f*B;

    /* 4. Normalize XYZ by the D65 reference white. */
    xr = x / 95.047f;
    yr = y / 100.0f;
    zr = z / 108.883f;

    /* 5. XYZ --> Lab: use cube root for large values, linear approximation for
     * small.
     */
    fx = (xr > eps) ? cbrtf(xr) : (k*xr + c);
    fy = (yr > eps) ? cbrtf(yr) : (k*yr + c);
    fz = (zr > eps) ? cbrtf(zr) : (k*zr + c);

    /* Computes final Lab values. lab_b used instead of b as a variable name to
     * avoid conflict with b in RGB input.
     */
    *L = 116.0f*fy - 16.0f;
    *a = 500.0f*(fx - fy);
    *lab_b = 200.0f*(fy - fz);
}

/* Compute perceptual color difference (ΔE2000) between Lab color (L1,a1,b1)
 * and a palette entry. Incorporates lightness, chroma, and hue corrections,
 * with blue-hue rotation compensation.
 *
 * Ref: Sharma et al. (2005), Color Res. Appl. 30:21–30.
 *      "The CIEDE2000 color-difference formula"
 */
static float ciede2000_Lab_vs_palette(float L1, float a1, float b1,
                                      const LabColor *p)
{
    const float kL = 1.0f, kC = 1.0f, kH = 1.0f; /* weighting factors */

    float C1, C2, C_ave, C7, G;
    float a1p, a2p, C1p, C2p, h1p, h2p;
    float dL, dC, dh, dH, Lp, Cp, hp;
    float T, hp_deg, dTheta, Cp7, Rc, dLp, Sl, Sc, Sh, Rt;
    float t1, t2, t3, dE, diff, hdiff;

    /* 1. Calculate chroma for input and palette color. */
    C1 = sqrtf(a1*a1 + b1*b1);
    C2 = p->C;
    C_ave = 0.5f * (C1 + C2);

    /* 2. Apply G factor to reduce non-uniformity along a* axis. */
    C7 = C_ave * C_ave * C_ave * C_ave * C_ave * C_ave * C_ave;
    /* G factor: compensates for non-linear perception along a*;
     * 6103515625 ≈ 25^7
     */
    G = 0.5f * (1.0f - sqrtf(C7 / (C7 + C7_FACTOR)));

    a1p = a1 * (1.0f + G); /* Adjusted a* for input. */
    a2p = p->a * (1.0f + G); /* Adjusted a* for palette. */

    /* 3. Calculate chroma (C') for input color after adjusting a* to correct
     * perceptual non-uniformity.
     */
    C1p = sqrtf(a1p * a1p + b1 * b1);
    C2p = sqrtf(a2p * a2p + p->b * p->b);

    /* 4. Calculate hue angles (h') in radians. */
    h1p = atan2f(b1, a1p);
    if (h1p < 0) {
        h1p += TWO_PI;
    }
    h2p = atan2f(p->b, a2p);
    if (h2p < 0) {
        h2p += TWO_PI;
    }

    /* 5. Differences in lightness and chroma. */
    dL = p->L - L1;
    dC = C2p - C1p;

    /* 6. Difference in hue (account for circular nature of hue). */
    if (C1p == 0.0f || C2p == 0.0f) {
        dh = 0.0f;
    } else {
        diff = h2p - h1p;
        if (fabsf(diff) <= PI) {
            dh = diff;
        } else if (diff > PI) {
            dh = diff - TWO_PI;
        } else {
            dh = diff + TWO_PI;
        }
    }

    dH = 2.0f * sqrtf(C1p * C2p) * sinf(dh * 0.5f); /* Hue difference. */

    /* 7. Average lightness and chroma. */
    Lp = 0.5f * (L1 + p->L);
    Cp = 0.5f * (C1p + C2p);

    /* 8. Mean hue angle for weighting functions. */
    if (C1p == 0.0f || C2p == 0.0f)
        hp = h1p + h2p;
    else {
        hdiff = fabsf(h1p - h2p);
        if (hdiff <= PI) {
            hp = 0.5f * (h1p + h2p);
        } else if (h1p + h2p < TWO_PI) {
            hp = 0.5f * (h1p + h2p + TWO_PI);
        } else {
            hp = 0.5f * (h1p + h2p - TWO_PI);
        }
    }

    /* 9. Hue rotation term T. */
    T = 1.0f
        - 0.17f * cosf(hp - DEG30)
        + 0.24f * cosf(2.0f * hp)
        + 0.32f * cosf(3.0f * hp + DEG6)
        - 0.20f * cosf(4.0f * hp - DEG63);

    /* 10. Rotation for blue region. */
    hp_deg = hp * RAD2DEG;
    dTheta = DEG30 * expf(-((hp_deg - 275.0f)*(hp_deg - 275.0f)) / 625.0f);
    Cp7 = Cp*Cp*Cp*Cp*Cp*Cp*Cp;
    Rc = 2.0f * sqrtf(Cp7 / (Cp7 + C7_FACTOR));

    /* 11. Weighting functions for lightness, chroma, and hue. */
    dLp = Lp - 50.0f;
    /* Lightness weighting: reduces influence of L differences near mid-gray. */
    Sl = 1.0f + 0.015f * (dLp*dLp) / sqrtf(20.0f + dLp*dLp);
    /* Chroma weighting: reduces influence of C differences for low-chroma. */
    Sc = 1.0f + 0.045f * Cp;
    /* Hue weighting: scales ΔH by chroma and hue rotation term T */
    Sh = 1.0f + 0.015f * Cp * T;
    Rt = -sinf(2.0f * dTheta) * Rc;

    /* 12. Combine weighted differences into ΔE. */
    t1 = dL / (kL * Sl);
    t2 = dC / (kC * Sc);
    t3 = dH / (kH * Sh);
    dE = t1*t1 + t2*t2 + t3*t3 + Rt * t2 * t3;

    return sqrtf(dE); /* Find perceptual difference. */
}

static void build_xterm_palette(void)
{
    /* First 16 colors: "basic" XTerm colors (black, red, green, etc.).*/
    static const uint8_t basic[16][3] = {
        {0,0,0},{128,0,0},{0,128,0},{128,128,0},
        {0,0,128},{128,0,128},{0,128,128},{192,192,192},
        {128,128,128},{255,0,0},{0,255,0},{255,255,0},
        {0,0,255},{255,0,255},{0,255,255},{255,255,255}
    };
    static const int levels[6] = {0,95,135,175,215,255};
    float L, a, lab_b;
    int r, g, b, i;
    uint8_t v;
    int idx = 16;

    memcpy(palette, basic, sizeof(basic));

    /* Builds cube from the six levels for RGB. */
    for (r = 0; r < 6; ++r)
        for (g = 0; g < 6; ++g)
            for (b = 0; b < 6; ++b) {
                palette[idx][0] = (uint8_t)levels[r];
                palette[idx][1] = (uint8_t)levels[g];
                palette[idx][2] = (uint8_t)levels[b];
                ++idx;
            }

    /* Build 6*6*6 color cube and 24-level grayscale ramp for XTerm palette. */
    for (i = 0; i < 24; ++i) {
        v = 8 + i * 10;
        palette[232 + i][0] = v;
        palette[232 + i][1] = v;
        palette[232 + i][2] = v;
    }

    /* Precomputes Lab for all 256 colors, saving computation during runtime
     * comparisons.
     */
    for (i = 0; i < 256; ++i) {
        rgb_to_lab(palette[i][0], palette[i][1], palette[i][2], &L, &a, &lab_b);
        xterm_lab[i].L = L;
        xterm_lab[i].a = a;
        xterm_lab[i].b = lab_b;
        xterm_lab[i].C = sqrtf(a * a + lab_b * lab_b);
    }
}

/* Find palette color closest to input RGB using CIEDE2000 ΔE. */
static int closest_xterm(uint8_t r, uint8_t g, uint8_t b,
                         uint8_t *cr, uint8_t *cg, uint8_t *cb)
{
    float L1, a1, b1, best_delta, d;
    int i, best_idx;

    rgb_to_lab(r, g, b, &L1, &a1, &b1);

    best_idx = 0;
    best_delta = 1e30f;

    for (i = 0; i < 256; ++i) {
        d = ciede2000_Lab_vs_palette(L1, a1, b1, &xterm_lab[i]);
        if (d < best_delta) {
            best_delta = d;
            best_idx = i;
        }
    }

    *cr = palette[best_idx][0];
    *cg = palette[best_idx][1];
    *cb = palette[best_idx][2];
    return best_idx;
}

int main(void)
{
    char input[100];
    unsigned int r, g, b;
    int idx;
    uint8_t cr, cg, cb;
    char *p;

    build_xterm_palette();

    /* Read hexadecimal color input from user */
    for (;;) {
        printf("Enter 6 hexadecimal digits (RRGGBB) or 'q': ");
        if (scanf("%99s", input) != 1)
            break;

        /* Convert uppercase to lowercase for consistent parsing. */
        for (p = input; *p; ++p)
            if (*p >= 'A' && *p <= 'F')
                *p += 'a' - 'A';

        /* Exit loop on q/quit/exit */
        if (!strcmp(input, "q")    ||
            !strcmp(input, "quit") ||
            !strcmp(input, "exit"))
            break;

        /* Check input length */
        if (strlen(input) != 6) {
            printf("Invalid. Input must be 6 hexadecimal digits.\n\n");
            continue;
        }

        /* Check if the hex code entered is a valid hex value */
        if (sscanf(input, "%2x%2x%2x", &r, &g, &b) != 3) {
            printf("Invalid hexadecimal digits. (0-9, a-f)\n\n");
            continue;
        }

        idx = closest_xterm((uint8_t)r, (uint8_t)g, (uint8_t)b, &cr, &cg, &cb);

        /* Print match information */
        printf("\n[Closest XTerm color]\n");
        printf("\033[48;2;%d;%d;%dm    \033[0m Index: %d\n", cr, cg, cb, idx);
        /* hhu & hhx are the standard-compliant format specifiers for uint_t */
        printf("\033[48;2;%d;%d;%dm    \033[0m RGB: (%hhu, %hhu, %hhu)\n",
               cr, cg, cb, cr, cg, cb);
        printf("\033[48;2;%d;%d;%dm    \033[0m Hex: #%02hhx%02hhx%02hhx\n\n",
               cr, cg, cb, cr, cg, cb);
    }
    return 0;
}
