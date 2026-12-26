// Quanta shaken out of empty space while the burst ends. Each mode is carried as alpha and beta, the amounts travelling each way, so |beta|^2
// counts what was made and stays clean even when it is tiny. Units: a_end H_end = 1. Time is conformal time; x = ln(a/a_end) is carried along.
//   chi'' + k^2 chi = W chi,   W = w2 (aH)^2 - m^2 a^2
// If crowd is set the field is pushed on by the bending of space (xi) and by its own crowd: m^2 = xi R + fac lam <phi^2>.
#include <math.h>
#include <stdlib.h>
typedef struct { double re, im; } cd;
static double X0, DX;
static int NX;
static double look(const double *t, double x) {
  double f = (x-X0)/DX; int i = (int)f;
  if (i < 0) i = 0;
  if (i > NX-2) i = NX-2;
  return t[i]+(t[i+1]-t[i])*(f-i);
}
// rate of change of every alpha and beta; returns <chi^2> with the empty-space part taken off
static double rates(int K, const double *k, const double *wk, const cd *a, const cd *b, double eta, double W, cd *da, cd *db) {
  double v = 0;
  for (int j = 0; j < K; j++) {
    double c = cos(2*k[j]*eta), s = sin(2*k[j]*eta), g = W/(2*k[j]);
    double br = b[j].re*c-b[j].im*s, bi = b[j].re*s+b[j].im*c, ar = a[j].re*c+a[j].im*s, ai = a[j].im*c-a[j].re*s;
    da[j].re = -g*(a[j].im+bi); da[j].im = g*(a[j].re+br);
    db[j].re = g*(b[j].im+ai);  db[j].im = -g*(b[j].re+ar);
    v += wk[j]*k[j]*k[j]*(b[j].re*b[j].re+b[j].im*b[j].im+a[j].re*br+a[j].im*bi);
  }
  return v/(2*M_PI*M_PI);
}
static double crowdsize(int K, const double *k, const double *wk, const cd *a, const cd *b, double eta, double *grad, double *kin) {
  double v = 0, g = 0, n = 0;
  for (int j = 0; j < K; j++) {
    double c = cos(2*k[j]*eta), s = sin(2*k[j]*eta), br = b[j].re*c-b[j].im*s, bi = b[j].re*s+b[j].im*c;
    double bb = b[j].re*b[j].re+b[j].im*b[j].im, cr = a[j].re*br+a[j].im*bi, m = wk[j]*k[j]*k[j]/(2*M_PI*M_PI);
    v += m*(bb+cr); g += .5*m*k[j]*k[j]*(bb+cr); n += .5*m*k[j]*k[j]*(bb-cr);
  }
  if (grad) { *grad = g; *kin = n; }
  return v > 0 ? v : 0;
}
int run(int nx, double x0, double dx, const double *lnaH, const double *w2, const double *e, int K, const double *k, const double *wk, double x, double xe,
        int crowd, double xi, double lam, double fac, double *beta2, double *norm, double *var, double *grad, double *kin) {
  X0 = x0; DX = dx; NX = nx;
  cd *m = calloc(12*K, sizeof(cd)), *a = m, *b = m+K, *A = m+2*K, *B = m+3*K, *da[4], *db[4];
  for (int i = 0; i < 4; i++) { da[i] = m+(4+2*i)*K; db[i] = m+(5+2*i)*K; }
  double top = 0, eta = 0, V = 0;
  for (int j = 0; j < K; j++) { a[j].re = 1; if (k[j] > top) top = k[j]; }
  while (x < xe) {
    double q = exp(look(lnaH, x)), h = fmin(.06/top, .004/q);                 // small enough for the fastest mode and for the background
    double qm = exp(look(lnaH, x+.5*h*q)), xm = x+.5*h*qm; qm = exp(look(lnaH, xm));
    double xn = x+h*qm, X[4] = {x, xm, xm, xn}, S[4] = {0, .5, .5, 1};
    for (int i = 0; i < 4; i++) {
      for (int j = 0; j < K; j++) {
        A[j] = a[j]; B[j] = b[j];
        if (i) { A[j].re += S[i]*h*da[i-1][j].re; A[j].im += S[i]*h*da[i-1][j].im; B[j].re += S[i]*h*db[i-1][j].re; B[j].im += S[i]*h*db[i-1][j].im; }
      }
      double qi = exp(look(lnaH, X[i])), W = look(w2, X[i])*qi*qi;
      if (crowd) W -= xi*6*(2-look(e, X[i]))*qi*qi+fac*lam*(i ? crowdsize(K, k, wk, A, B, eta+S[i]*h, 0, 0) : V);
      rates(K, k, wk, A, B, eta+S[i]*h, W, da[i], db[i]);
    }
    for (int j = 0; j < K; j++) {
      a[j].re += h/6*(da[0][j].re+2*da[1][j].re+2*da[2][j].re+da[3][j].re); a[j].im += h/6*(da[0][j].im+2*da[1][j].im+2*da[2][j].im+da[3][j].im);
      b[j].re += h/6*(db[0][j].re+2*db[1][j].re+2*db[2][j].re+db[3][j].re); b[j].im += h/6*(db[0][j].im+2*db[1][j].im+2*db[2][j].im+db[3][j].im);
    }
    x = xn; eta += h;
    if (crowd) V = crowdsize(K, k, wk, a, b, eta, grad, kin);
  }
  for (int j = 0; j < K; j++) { beta2[j] = b[j].re*b[j].re+b[j].im*b[j].im; norm[j] = a[j].re*a[j].re+a[j].im*a[j].im-beta2[j]; }
  *var = V; free(m); return 0;
}
