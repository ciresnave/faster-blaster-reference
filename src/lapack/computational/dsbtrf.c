/* DSBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dsbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dsbtrf: no-underscore C alias for Fortran-convention dsbtrf_ */
void dsbtrf(int *info) {
    dsbtrf_(info);
}
