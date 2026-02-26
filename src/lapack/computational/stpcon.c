/* STPCON: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stpcon_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stpcon: no-underscore C alias for Fortran-convention stpcon_ */
void stpcon(int *info) {
    stpcon_(info);
}
