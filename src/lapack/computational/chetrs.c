/* CHETRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void chetrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chetrs: no-underscore C alias for Fortran-convention chetrs_ */
void chetrs(int *info) {
    chetrs_(info);
}
