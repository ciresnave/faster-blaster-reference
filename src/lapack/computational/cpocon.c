/* CPOCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpocon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpocon: no-underscore C alias for Fortran-convention cpocon_ */
void cpocon(int *info) {
    cpocon_(info);
}
