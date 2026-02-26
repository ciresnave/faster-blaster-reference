/* STPTRS: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stptrs_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stptrs: no-underscore C alias for Fortran-convention stptrs_ */
void stptrs(int *info) {
    stptrs_(info);
}
