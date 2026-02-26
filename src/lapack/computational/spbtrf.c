/* SPBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void spbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* spbtrf: no-underscore C alias for Fortran-convention spbtrf_ */
void spbtrf(int *info) {
    spbtrf_(info);
}
