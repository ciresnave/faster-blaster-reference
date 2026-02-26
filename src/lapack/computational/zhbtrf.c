/* ZHBTRF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void zhbtrf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* zhbtrf: no-underscore C alias for Fortran-convention zhbtrf_ */
void zhbtrf(int *info) {
    zhbtrf_(info);
}
