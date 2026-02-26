/* CLABRD: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void clabrd_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* clabrd: no-underscore C alias for Fortran-convention clabrd_ */
void clabrd(int *info) {
    clabrd_(info);
}
