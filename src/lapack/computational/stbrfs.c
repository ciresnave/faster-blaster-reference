/* STBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stbrfs: no-underscore C alias for Fortran-convention stbrfs_ */
void stbrfs(int *info) {
    stbrfs_(info);
}
