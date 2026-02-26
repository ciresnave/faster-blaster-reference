/* CPPRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpprfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpprfs: no-underscore C alias for Fortran-convention cpprfs_ */
void cpprfs(int *info) {
    cpprfs_(info);
}
