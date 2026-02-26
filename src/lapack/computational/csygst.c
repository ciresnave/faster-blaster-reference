/* CSYGST: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void csygst_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csygst: no-underscore C alias for Fortran-convention csygst_ */
void csygst(int *info) {
    csygst_(info);
}
