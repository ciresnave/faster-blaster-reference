/* DTRRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtrrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtrrfs: no-underscore C alias for Fortran-convention dtrrfs_ */
void dtrrfs(int *info) {
    dtrrfs_(info);
}
