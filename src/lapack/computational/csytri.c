/* CSYTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void csytri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csytri: no-underscore C alias for Fortran-convention csytri_ */
void csytri(int *info) {
    csytri_(info);
}
