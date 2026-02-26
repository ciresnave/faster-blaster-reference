/* ZPBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zpbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpbrfs: no-underscore C alias for Fortran-convention zpbrfs_ */
void zpbrfs(int *info) {
    zpbrfs_(info);
}
