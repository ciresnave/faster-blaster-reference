/* DTBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtbrfs: no-underscore C alias for Fortran-convention dtbrfs_ */
void dtbrfs(int *info) {
    dtbrfs_(info);
}
