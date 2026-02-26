/* STBTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stbtrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stbtrs: no-underscore C alias for Fortran-convention stbtrs_ */
void stbtrs(int *info) {
    stbtrs_(info);
}
