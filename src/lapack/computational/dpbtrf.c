/* DPBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void dpbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* dpbtrf: no-underscore C alias for Fortran-convention dpbtrf_ */
void dpbtrf(int *info) {
    dpbtrf_(info);
}
