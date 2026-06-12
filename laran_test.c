#include <stdio.h>
#include <stdint.h>

double dlaran(int32_t *iseed) {
    int32_t i1, i2, i3, i4;
    int32_t it1, it2, it3, it4;
    double res;

    i1 = iseed[0];
    i2 = iseed[1];
    i3 = iseed[2];
    i4 = iseed[3];

    /* Multiply the seed by 3110431050285 = 11*13*17*19*23*25*27*29*31 */
    /* and add 1. The multiplier is 2^41 + 2^40 + ... */
    /* In the C translation of DLARAN, we follow the logic: */
    /* it1 = i1*2549 + i2*2508 + i3*322 + i4*494 + 1 */
    /* it2 = i2*2549 + i3*2508 + i4*322 */
    /* it3 = i3*2549 + i4*2508 */
    /* it4 = i4*2549 */
    
    /* However, the standard LAPACK dlaran implementation uses: */
    /* it1 = iseed[0]*2549 + iseed[1]*2508 + iseed[2]*322 + iseed[3]*494 + 1; */
    /* it2 = iseed[1]*2549 + iseed[2]*2508 + iseed[3]*322; */
    /* it3 = iseed[2]*2549 + iseed[3]*2508; */
    /* it4 = iseed[3]*2549; */
    /* iseed[0] = it1 % 4096; it2 += it1 / 4096; */
    /* iseed[1] = it2 % 4096; it3 += it2 / 4096; */
    /* iseed[2] = it3 % 4096; it4 += it3 / 4096; */
    /* iseed[3] = it4 % 4096; */

    it1 = i1 * 2549 + i2 * 2508 + i3 * 322 + i4 * 494 + 1;
    iseed[0] = it1 % 4096;
    it2 = (it1 / 4096) + i2 * 2549 + i3 * 2508 + i4 * 322;
    iseed[1] = it2 % 4096;
    it3 = (it2 / 4096) + i3 * 2549 + i4 * 2508;
    iseed[2] = it3 % 4096;
    it4 = (it3 / 4096) + i4 * 2549;
    iseed[3] = it4 % 4096;

    res = (double)iseed[0] / 4096.0;
    res = (res + (double)iseed[1]) / 4096.0;
    res = (res + (double)iseed[2]) / 4096.0;
    res = (res + (double)iseed[3]) / 4096.0;
    return res;
}

int main() {
    int32_t seed[4];
    double r1, r2;

    // Task 1: first laran output and updated seed
    seed[0] = 1; seed[1] = 2; seed[2] = 3; seed[3] = 5;
    r1 = dlaran(seed);
    printf("1) LARAN output: %.15f\n", r1);
    printf("   Updated seed: [%d, %d, %d, %d]\n", seed[0], seed[1], seed[2], seed[3]);

    // Task 2: idist=2 output = 2*t1-1
    seed[0] = 1; seed[1] = 2; seed[2] = 3; seed[3] = 5;
    r1 = dlaran(seed);
    printf("2) idist=2 output: %.15f\n", 2.0 * r1 - 1.0);
    printf("   Updated seed: [%d, %d, %d, %d]\n", seed[0], seed[1], seed[2], seed[3]);

    // Task 3: idist=3 output using two successive laran calls
    seed[0] = 1; seed[1] = 2; seed[2] = 3; seed[3] = 5;
    r1 = dlaran(seed);
    r2 = dlaran(seed);
    printf("3) idist=3 (two calls):\n");
    printf("   r1: %.15f, r2: %.15f\n", r1, r2);
    printf("   Updated seed: [%d, %d, %d, %d]\n", seed[0], seed[1], seed[2], seed[3]);

    return 0;
}