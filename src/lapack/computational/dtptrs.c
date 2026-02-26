/* DTPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dtptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dtptrs: no-underscore C alias for Fortran-convention dtptrs_ */
void dtptrs(int *info) {
    dtptrs_(info);
}
