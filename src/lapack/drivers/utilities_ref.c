#include "../include/complex_math_builtins.h"
#include <fbr_export.h>
/* SLAMCH - Single-precision machine precision constants */
FBR_EXPORT float slamch_ref(char cmach)
{
    switch (toupper(cmach)) {
        case 'E':  /* Machine epsilon (relative) */
            return FLT_EPSILON;
        case 'S':  /* Safe minimum */
            return FLT_MIN;
        case 'B':  /* Base (2 for IEEE) */
            return 2.0f;
        case 'P':  /* Precision (B^-T where T=mantissa bits) */
            return FLT_EPSILON * 2.0f;
        case 'N':  /* Number of mantissa bits */
            return 24.0f;
        case 'R':  /* Rounding mode (1 for chop, 2 for nearest) */
            return 2.0f;
        case 'M':  /* Underflow exponent */
            return (float)FLT_MIN_EXP;
        case 'U':  /* Underflow threshold */
            return FLT_MIN;
        case 'L':  /* Overflow exponent */
            return (float)FLT_MAX_EXP;
        case 'O':  /* Overflow threshold */
            return FLT_MAX;
        default:
            return 0.0f;
    }
}

/* DLAMCH - Double-precision machine precision constants */
FBR_EXPORT double dlamch_ref(char cmach)
{
    switch (toupper(cmach)) {
        case 'E':
            return DBL_EPSILON;
        case 'S':
            return DBL_MIN;
        case 'B':
            return 2.0;
        case 'P':
            return DBL_EPSILON * 2.0;
        case 'N':
            return 53.0;
        case 'R':
            return 2.0;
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

/* ILAENV - Environment inquiry for optimization parameters */
FBR_EXPORT int ilaenv_ref(int ispec, const char *name, const char *opts, int n1, int n2, int n3, int n4)
{
    /* Return default tuning parameters for LAPACK routines */
    switch (ispec) {
        case 1:  /* ISPEC=1: block size for SGETRF */
            return 64;
        case 2:  /* ISPEC=2: block size for SGETRI */
            return 64;
        case 3:  /* ISPEC=3: block size for SGETRS */
            return 64;
        case 4:  /* ISPEC=4: block size for SGEHRD */
            return 64;
        case 5:  /* ISPEC=5: minimal block size for SGEQRF */
            return 64;
        case 6:  /* ISPEC=6: cross-over point for SORMLQ */
            return 128;
        case 7:  /* ISPEC=7: cross-over point for SORMQR */
            return 128;
        case 8:  /* ISPEC=8: cross-over point for SORMRZ */
            return 128;
        case 9:  /* ISPEC=9: max threads */
            return 1;
        case 10:  /* ISPEC=10: max cache size (KB) */
            return 8192;
        case 11:  /* ISPEC=11: L2 cache associativity */
            return 8;
        case 12:  /* ISPEC=12: L2 cache lines */
            return 64;
        case 13:  /* ISPEC=13: level of cache line in MB */
            return 1024;
        case 14:  /* ISPEC=14: level of recursion depth */
            return 2;
        case 15:  /* ISPEC=15: blocking for reduction routines */
            return 32;
        case 16:  /* ISPEC=16: blocking for SSYGST/ZHEGST */
            return 32;
        default:
            return 1;
    }
}

/* LSAME - Check if two characters are the same (case-insensitive) */
FBR_EXPORT int lsame_ref(char ca, char cb)
{
    return toupper(ca) == toupper(cb);
}

/* SLASRT - Sort vector in ascending/descending order */
FBR_EXPORT void slasrt_ref(char id, int n, float *d)
{
    if (n <= 1) return;
    
    /* Simple insertion sort for reference implementation */
    for (int i = 1; i < n; i++) {
        float val = d[i];
        int j = i - 1;
        
        if (toupper(id) == 'I') {  /* Ascending order */
            while (j >= 0 && d[j] > val) {
                d[j+1] = d[j];
                j--;
            }
        } else {  /* Descending order (D) */
            while (j >= 0 && d[j] < val) {
                d[j+1] = d[j];
                j--;
            }
        }
        d[j+1] = val;
    }
}

/* DLASRT - Double-precision vector sort */
FBR_EXPORT void dlasrt_ref(char id, int n, double *d)
{
    if (n <= 1) return;
    
    for (int i = 1; i < n; i++) {
        double val = d[i];
        int j = i - 1;
        
        if (toupper(id) == 'I') {
            while (j >= 0 && d[j] > val) {
                d[j+1] = d[j];
                j--;
            }
        } else {
            while (j >= 0 && d[j] < val) {
                d[j+1] = d[j];
                j--;
            }
        }
        d[j+1] = val;
    }
}


