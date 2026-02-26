/* SORMRZ: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void sormrz_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* sormrz: no-underscore C alias for Fortran-convention sormrz_ */
void sormrz(int *info) {
    sormrz_(info);
}
