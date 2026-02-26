/* ZSYTRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zsytrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zsytrd: no-underscore C alias for Fortran-convention zsytrd_ */
void zsytrd(int *info) {
    zsytrd_(info);
}
