/* CHETRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void chetri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chetri: no-underscore C alias for Fortran-convention chetri_ */
void chetri(int *info) {
    chetri_(info);
}
