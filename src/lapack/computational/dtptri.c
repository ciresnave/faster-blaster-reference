/* DTPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtptri: no-underscore C alias for Fortran-convention dtptri_ */
void dtptri(int *info) {
    dtptri_(info);
}
