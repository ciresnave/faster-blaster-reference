/* CPORFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cporfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cporfs: no-underscore C alias for Fortran-convention cporfs_ */
void cporfs(int *info) {
    cporfs_(info);
}
