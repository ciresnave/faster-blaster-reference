/* CSTEIN: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cstein_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cstein: no-underscore C alias for Fortran-convention cstein_ */
void cstein(int *info) {
    cstein_(info);
}
