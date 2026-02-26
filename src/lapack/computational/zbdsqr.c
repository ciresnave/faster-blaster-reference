/* ZBDSQR: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zbdsqr_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zbdsqr: no-underscore C alias for Fortran-convention zbdsqr_ */
void zbdsqr(int *info) {
    zbdsqr_(info);
}
