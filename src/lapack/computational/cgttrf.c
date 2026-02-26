/* CGTTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgttrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgttrf: no-underscore C alias for Fortran-convention cgttrf_ */
void cgttrf(int *info) {
    cgttrf_(info);
}
