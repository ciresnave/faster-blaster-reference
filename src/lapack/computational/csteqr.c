/* CSTEQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void csteqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csteqr: no-underscore C alias for Fortran-convention csteqr_ */
void csteqr(int *info) {
    csteqr_(info);
}
