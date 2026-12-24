/* Are the tries in a file in the order they were made, or were they shuffled?
   Reads a "measurements" file. For each bit it compares how often it came up 1 in the first half and in the second half.
   In a shuffled file the halves differ only by chance. A machine drifts, so in a time-ordered file some bits differ by far more. */
#include <stdio.h>
#include <string.h>
#include <math.h>
int main(int argc, char **argv) {
    static char s[128]; static long one[2][64]; long n = 0, N = 0; int b = 0;
    FILE *f = fopen(argv[1], "r"); if (!f) return 1;
    while (fgets(s, sizeof s, f)) N++;
    rewind(f);
    while (fgets(s, sizeof s, f)) { b = (int)strspn(s, "01"); int h = n >= N / 2; for (int i = 0; i < b; i++) one[h][i] += s[i] == '1'; n++; }
    double worst = 0, chi = 0, half = N / 2.0;
    for (int i = 0; i < b; i++) { double p = one[0][i] / half, q = one[1][i] / half, m = (p + q) / 2, z = (p - q) / sqrt(2 * m * (1 - m) / half); chi += z * z; if (fabs(z) > fabs(worst)) worst = z; }
    printf("%d %.1f %.1f\n", b, chi, worst);
    return 0;
}
