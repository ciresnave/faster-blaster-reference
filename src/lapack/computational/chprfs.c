/* CHPRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void chprfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chprfs: no-underscore C alias for Fortran-convention chprfs_ */
void chprfs(int *info) {
    chprfs_(info);
}
