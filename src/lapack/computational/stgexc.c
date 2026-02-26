/* STGEXC: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stgexc_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stgexc: no-underscore C alias for Fortran-convention stgexc_ */
void stgexc(int *info) {
    stgexc_(info);
}
