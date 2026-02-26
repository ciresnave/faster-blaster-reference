/* SSBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void ssbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* ssbtrf: no-underscore C alias for Fortran-convention ssbtrf_ */
void ssbtrf(int *info) {
    ssbtrf_(info);
}
