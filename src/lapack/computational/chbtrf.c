/* CHBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void chbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* chbtrf: no-underscore C alias for Fortran-convention chbtrf_ */
void chbtrf(int *info) {
    chbtrf_(info);
}
