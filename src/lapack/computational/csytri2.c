/* CSYTRI2: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void csytri2_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* csytri2: no-underscore C alias for Fortran-convention csytri2_ */
void csytri2(int *info) {
    csytri2_(info);
}
