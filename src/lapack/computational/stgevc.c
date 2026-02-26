/* STGEVC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stgevc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stgevc: no-underscore C alias for Fortran-convention stgevc_ */
void stgevc(int *info) {
    stgevc_(info);
}
