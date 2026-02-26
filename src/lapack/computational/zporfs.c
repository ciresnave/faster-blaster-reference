/* ZPORFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zporfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zporfs: no-underscore C alias for Fortran-convention zporfs_ */
void zporfs(int *info) {
    zporfs_(info);
}
