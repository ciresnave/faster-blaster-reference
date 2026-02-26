/* ZPTTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zpttrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpttrf: no-underscore C alias for Fortran-convention zpttrf_ */
void zpttrf(int *info) {
    zpttrf_(info);
}
