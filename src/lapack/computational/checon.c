/* CHECON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void checon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* checon: no-underscore C alias for Fortran-convention checon_ */
void checon(int *info) {
    checon_(info);
}
