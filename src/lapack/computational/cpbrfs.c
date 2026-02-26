/* CPBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpbrfs: no-underscore C alias for Fortran-convention cpbrfs_ */
void cpbrfs(int *info) {
    cpbrfs_(info);
}
