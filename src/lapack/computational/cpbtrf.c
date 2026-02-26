/* CPBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cpbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cpbtrf: no-underscore C alias for Fortran-convention cpbtrf_ */
void cpbtrf(int *info) {
    cpbtrf_(info);
}
