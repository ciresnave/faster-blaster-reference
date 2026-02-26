/* ZPBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zpbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zpbtrf: no-underscore C alias for Fortran-convention zpbtrf_ */
void zpbtrf(int *info) {
    zpbtrf_(info);
}
