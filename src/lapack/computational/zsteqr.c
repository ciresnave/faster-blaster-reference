/* ZSTEQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zsteqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsteqr: no-underscore C alias for Fortran-convention zsteqr_ */
void zsteqr(int *info) {
    zsteqr_(info);
}
