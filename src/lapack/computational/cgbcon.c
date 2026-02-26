/* CGBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgbcon: no-underscore C alias for Fortran-convention cgbcon_ */
void cgbcon(int *info) {
    cgbcon_(info);
}
