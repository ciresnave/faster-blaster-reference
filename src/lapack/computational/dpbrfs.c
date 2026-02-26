/* DPBRFS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dpbrfs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpbrfs: no-underscore C alias for Fortran-convention dpbrfs_ */
void dpbrfs(int *info) {
    dpbrfs_(info);
}
