/* DLABRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dlabrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dlabrd: no-underscore C alias for Fortran-convention dlabrd_ */
void dlabrd(int *info) {
    dlabrd_(info);
}
