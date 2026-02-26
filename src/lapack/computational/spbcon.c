/* SPBCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void spbcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spbcon: no-underscore C alias for Fortran-convention spbcon_ */
void spbcon(int *info) {
    spbcon_(info);
}
