/* Turns one "amplitudes" file from Google's 2019 data into how well each try matched the quantum rules.
   Line i holds the bits seen on try i and the amplitude the rules give for those bits. We write w_i = 2^n |amp|^2 - 1.
   If a try follows the rules perfectly, w averages about 1. If the bits are just random, it averages 0. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int main(int argc, char **argv) {
    FILE *f = fopen(argv[1], "rb"), *o = fopen(argv[2], "wb");
    if (!f || !o) return 1;
    fseek(f, 0, SEEK_END); long n = ftell(f); rewind(f);
    char *b = malloc(n + 1), *p = b;
    if (fread(b, 1, n, f) != (size_t)n) return 2;
    b[n] = 0;
    long lines = 0;
    while (*p) {
        int bits = 0;
        while (*p == '0' || *p == '1') { p++; bits++; }
        if (!bits) { if (*p == '\n' || *p == '\r') { p++; continue; } return 3; }
        double re = strtod(p, &p), im = strtod(p, &p);
        float w = (float)(ldexp(re * re + im * im, bits) - 1);
        fwrite(&w, 4, 1, o); lines++;
        while (*p && *p != '\n') p++;
        if (*p) p++;
    }
    fclose(o);
    printf("%ld\n", lines);
    return 0;
}
