/* STGSYL: LAPACK Computational Routine - LAPACK Computational Routine */
#include <stddef.h>
void stgsyl_(int *info)
{
    /* Stub implementation. Algorithm not yet available. */
    if (info != NULL) {
        *info = -999;  /* Not yet implemented */
    }
}

/* stgsyl: no-underscore C alias for Fortran-convention stgsyl_ */
void stgsyl(int *info) {
    stgsyl_(info);
}
