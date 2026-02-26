/* CSYTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void csytrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csytrs: no-underscore C alias for Fortran-convention csytrs_ */
void csytrs(int *info) {
    csytrs_(info);
}
