/* STBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stbcon: no-underscore C alias for Fortran-convention stbcon_ */
void stbcon(int *info) {
    stbcon_(info);
}
