#include <blas_reference.h>
#include <float.h>

#ifdef __FLT_ROUNDS__
#define FB_FLT_ROUNDS __FLT_ROUNDS__
#else
#define FB_FLT_ROUNDS 1
#endif

static char fb_lamch_upper(char code) {
    if (code >= 'a' && code <= 'z') {
        return (char)(code - ('a' - 'A'));
    }
    return code;
}

static float fb_slamch_eps(void) {
    return (FB_FLT_ROUNDS == 1) ? (FLT_EPSILON * 0.5F) : FLT_EPSILON;
}

static double fb_dlamch_eps(void) {
    return (FB_FLT_ROUNDS == 1) ? (DBL_EPSILON * 0.5) : DBL_EPSILON;
}

FBR_EXPORT float slamch_(const char *cmach) {
    char code = fb_lamch_upper(*cmach);
    float eps = fb_slamch_eps();

    switch (code) {
    case 'E':
        return eps;
    case 'S':
        return FLT_MIN;
    case 'B':
        return (float)FLT_RADIX;
    case 'P':
        return eps * (float)FLT_RADIX;
    case 'N':
        return (float)FLT_MANT_DIG;
    case 'R':
        return (FB_FLT_ROUNDS == 1) ? 1.0F : 0.0F;
    case 'M':
        return (float)FLT_MIN_EXP;
    case 'U':
        return FLT_MIN;
    case 'L':
        return (float)FLT_MAX_EXP;
    case 'O':
        return FLT_MAX;
    default:
        return 0.0F;
    }
}

FBR_EXPORT double dlamch_(const char *cmach) {
    char code = fb_lamch_upper(*cmach);
    double eps = fb_dlamch_eps();

    switch (code) {
    case 'E':
        return eps;
    case 'S':
        return DBL_MIN;
    case 'B':
        return (double)FLT_RADIX;
    case 'P':
        return eps * (double)FLT_RADIX;
    case 'N':
        return (double)DBL_MANT_DIG;
    case 'R':
        return (FB_FLT_ROUNDS == 1) ? 1.0 : 0.0;
    case 'M':
        return (double)DBL_MIN_EXP;
    case 'U':
        return DBL_MIN;
    case 'L':
        return (double)DBL_MAX_EXP;
    case 'O':
        return DBL_MAX;
    default:
        return 0.0;
    }
}
