/* ZPPTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zpptrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpptrf: no-underscore C alias for Fortran-convention zpptrf_ */
void zpptrf(int *info) {
    zpptrf_(info);
}
