/* CBDSQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cbdsqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cbdsqr: no-underscore C alias for Fortran-convention cbdsqr_ */
void cbdsqr(int *info) {
    cbdsqr_(info);
}
