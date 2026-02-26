/* SGERQ2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sgerq2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sgerq2: no-underscore C alias for Fortran-convention sgerq2_ */
void sgerq2(int *info) {
    sgerq2_(info);
}
