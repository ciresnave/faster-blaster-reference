#include <blas_reference.h>

FBR_EXPORT float slamch_(const char *cmach)
{{
    /* CMACH: E, EPS, S, B, P, N, RND, MIN, U, O */
    switch (*cmach) {{
        case 'E': return FLT_EPSILON;
        case 'e': return FLT_EPSILON;
        case 'S': return FLT_MIN;
        case 's': return FLT_MIN;
        case 'B': return 2.0f;
        case 'b': return 2.0f;
        case 'P': return FLT_EPSILON * 2.0f;
        case 'p': return FLT_EPSILON * 2.0f;
        case 'N': return 24.0f;  /* mantissa bits */
        case 'n': return 24.0f;
        case 'R': return 1.0f;   /* rounding = 1 for IEEE */
        case 'r': return 1.0f;
        case 'M': return FLT_MIN;
        case 'm': return FLT_MIN;
        case 'U': return FLT_MIN * FLT_EPSILON;
        case 'u': return FLT_MIN * FLT_EPSILON;
        case 'O': return FLT_MAX;
        case 'o': return FLT_MAX;
        default: return 0.0f;
    }}
}}

FBR_EXPORT double dlamch_(const char *cmach)
{{
    switch (*cmach) {{
        case 'E': return DBL_EPSILON;
        case 'e': return DBL_EPSILON;
        case 'S': return DBL_MIN;
        case 's': return DBL_MIN;
        case 'B': return 2.0;
        case 'b': return 2.0;
        case 'P': return DBL_EPSILON * 2.0;
        case 'p': return DBL_EPSILON * 2.0;
        case 'N': return 53.0;  /* mantissa bits */
        case 'n': return 53.0;
        case 'R': return 1.0;
        case 'r': return 1.0;
        case 'M': return DBL_MIN;
        case 'm': return DBL_MIN;
        case 'U': return DBL_MIN * DBL_EPSILON;
        case 'u': return DBL_MIN * DBL_EPSILON;
        case 'O': return DBL_MAX;
        case 'o': return DBL_MAX;
        default: return 0.0;
    }}
}}

/* dlamch: no-underscore C alias for Fortran-convention dlamch_ */
FBR_EXPORT double dlamch(const char *cmach) {
    return dlamch_(cmach);
}

/* slamch: no-underscore C alias for Fortran-convention slamch_ */
FBR_EXPORT float slamch(const char *cmach) {
    return slamch_(cmach);
}
