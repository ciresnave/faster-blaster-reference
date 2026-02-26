/* CHPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void chptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chptrs: no-underscore C alias for Fortran-convention chptrs_ */
void chptrs(int *info) {
    chptrs_(info);
}
