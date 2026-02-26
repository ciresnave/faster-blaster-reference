/* ZPTRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zptrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zptrfs: no-underscore C alias for Fortran-convention zptrfs_ */
void zptrfs(int *info) {
    zptrfs_(info);
}
