/* DTBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtbcon: no-underscore C alias for Fortran-convention dtbcon_ */
void dtbcon(int *info) {
    dtbcon_(info);
}
