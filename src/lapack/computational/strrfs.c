/* STRRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void strrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* strrfs: no-underscore C alias for Fortran-convention strrfs_ */
void strrfs(int *info) {
    strrfs_(info);
}
