/* CHPTRI: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void chptri_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chptri: no-underscore C alias for Fortran-convention chptri_ */
void chptri(int *info) {
    chptri_(info);
}
