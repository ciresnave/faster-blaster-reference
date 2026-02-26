/* DTBTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtbtrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtbtrs: no-underscore C alias for Fortran-convention dtbtrs_ */
void dtbtrs(int *info) {
    dtbtrs_(info);
}
