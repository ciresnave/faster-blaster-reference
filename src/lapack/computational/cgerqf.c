/* CGERQF: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void cgerqf_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* cgerqf: no-underscore C alias for Fortran-convention cgerqf_ */
void cgerqf(int *info) {
    cgerqf_(info);
}
