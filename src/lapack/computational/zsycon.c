/* ZSYCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zsycon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsycon: no-underscore C alias for Fortran-convention zsycon_ */
void zsycon(int *info) {
    zsycon_(info);
}
