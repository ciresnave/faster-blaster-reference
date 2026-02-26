/* CHERFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cherfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cherfs: no-underscore C alias for Fortran-convention cherfs_ */
void cherfs(int *info) {
    cherfs_(info);
}
