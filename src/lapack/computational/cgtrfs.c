/* CGTRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgtrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgtrfs: no-underscore C alias for Fortran-convention cgtrfs_ */
void cgtrfs(int *info) {
    cgtrfs_(info);
}
