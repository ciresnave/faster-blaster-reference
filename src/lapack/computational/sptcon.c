/* SPTCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sptcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sptcon: no-underscore C alias for Fortran-convention sptcon_ */
void sptcon(int *info) {
    sptcon_(info);
}
