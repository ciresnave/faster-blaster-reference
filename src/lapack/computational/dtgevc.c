/* DTGEVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtgevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtgevc: no-underscore C alias for Fortran-convention dtgevc_ */
void dtgevc(int *info) {
    dtgevc_(info);
}
