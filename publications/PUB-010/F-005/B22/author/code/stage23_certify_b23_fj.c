/*
 * stage23_certify_b23_fj.c
 * Branch B (E7-NEXT-B) — Stage 23 CERTIFY Mode (with %.17g export patch)
 *
 * Strictly G1/G3-FREE B22 Full Family-Jensen with:
 *   1. Exact closed-form geo_sq = q*(A^2 + 2*A*r/omr + r*(1+r)/omr^2)
 *   2. Explicit separation of 7|Q (omega = m + 4) AND 7∤Q (omega = m + 3!) in EVERY profile:
 *      (2,1,*), (2,2,*), and (v3=2, 5|Q)
 *   3. Full per-slot theta_s <= 0.50 (DLLY Lemma 2.1 domain verbatim!)
 *   4. Strict FE_UPWARD / FE_DOWNWARD volatile directed rounding (-O2 -frounding-math -fno-fast-math)
 *   5. ALL 100 raw (b15, x45, b21, x63) configs for 7|Q; ALL 10 raw (b15, x45) configs for 7∤Q
 *   6. Exports exact integer-scaled witnesses p_num[5] (sum = 10000) AND full th_vec to stage23_witnesses_17g.json
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <fenv.h>
#include <time.h>

#pragma STDC FENV_ACCESS ON

#define CAP 16000
#define MAX_A 10
#define MAX_X0 144
#define NP 64
#define P_SCALE 10000

static const int PRIMES_11[NP] = {
    11, 13, 17, 19, 23, 29, 31, 37, 41, 43,
    47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
    97, 101, 103, 107, 109, 113, 127, 131, 137, 139,
    149, 151, 157, 163, 167, 173, 179, 181, 191, 193,
    197, 199, 211, 223, 227, 229, 233, 239, 241, 251,
    257, 263, 269, 271, 277, 281, 283, 293, 307, 311,
    313, 317, 331, 337
};

static inline double add_up(double a, double b) { volatile double x=a, y=b; fesetround(FE_UPWARD);   volatile double r=x+y; return r; }
static inline double sub_up(double a, double b) { volatile double x=a, y=b; fesetround(FE_UPWARD);   volatile double r=x-y; return r; }
static inline double mul_up(double a, double b) { volatile double x=a, y=b; fesetround(FE_UPWARD);   volatile double r=x*y; return r; }
static inline double div_up(double a, double b) { volatile double x=a, y=b; fesetround(FE_UPWARD);   volatile double r=x/y; return r; }
static inline double add_dn(double a, double b) { volatile double x=a, y=b; fesetround(FE_DOWNWARD); volatile double r=x+y; return r; }
static inline double sub_dn(double a, double b) { volatile double x=a, y=b; fesetround(FE_DOWNWARD); volatile double r=x-y; return r; }
static inline double mul_dn(double a, double b) { volatile double x=a, y=b; fesetround(FE_DOWNWARD); volatile double r=x*y; return r; }
static inline double div_dn(double a, double b) { volatile double x=a, y=b; fesetround(FE_DOWNWARD); volatile double r=x/y; return r; }

typedef struct { double L1, lin, D2[MAX_X0], C_quad; } DPProfile;

static void run_dp_fast(int m, const int *th_vec, DPProfile *out) {
    static double cur[CAP + 1], nxt[CAP + 1];
    memset(cur, 0, sizeof(cur)); cur[1] = 1.0;
    memset(out, 0, sizeof(*out));
    double ey2 = 1.0, tm = 0.0, tex = 0.0;
    for (int s = 0; s < m; s++) {
        int p = PRIMES_11[s], th_num = th_vec[s];
        double th = th_num / 1000.0, om = (1000 - th_num) / 1000.0, den = p - 1.0;
        double tu[MAX_A + 1], qa = 1.0; tu[0] = 1.0;
        for (int a = 1; a <= MAX_A; a++) { qa *= p; double v = 1.0 / (om * qa); tu[a] = (v < tu[a-1]) ? v : tu[a-1]; }
        double pm_a[MAX_A]; for (int a = 0; a < MAX_A; a++) pm_a[a] = tu[a] - tu[a+1];
        double tA = tu[MAX_A], tm1 = tA * ((MAX_A + 2) + 1.0 / den);
        double em = 1.0 + 1.0 / (den * om);
        double em2 = 1.0 + (3.0 * p - 1.0) / (den * den * om);
        out->C_quad += ey2 / (4.0 * th * om * den * den);
        ey2 *= em2;
        if (tm > 0.0) out->lin += (tex / den) / om;
        double thd = th * den;
        for (int M = 1; M <= CAP; M++) {
            double pm = cur[M]; if (pm == 0.0) continue;
            double md = (double)M;
            if (md * MAX_X0 <= thd) continue;
            double r1 = md / den;
            if (r1 > th) out->L1 += pm * (r1 - th) / om;
            int k = (int)floor(thd / md);
            int tl = (k - 1 < 1) ? 1 : (k - 1);
            int th2 = (k + 2 >= MAX_X0) ? (MAX_X0 - 1) : (k + 2);
            for (int t = tl; t <= th2; t++) {
                if (md * (t - 1) / den >= th) continue;
                double uh = md * (t + 1) / den, ul = md * (t - 1) / den, um = md * t / den;
                double fh = (uh > th) ? (uh - th) / om : 0.0;
                double fl = (ul > th) ? (ul - th) / om : 0.0;
                double fm = (um > th) ? (um - th) / om : 0.0;
                double d2 = fh + fl - 2.0 * fm;
                if (d2 > 0.0) out->D2[t] += pm * d2;
            }
        }
        memset(nxt, 0, sizeof(nxt));
        double ntm = tm, ntex = tex * em;
        for (int M = 1; M <= CAP; M++) {
            double pm = cur[M]; if (pm == 0.0) continue;
            if (tA > 0.0) { ntm += pm * tA; ntex += pm * (double)M * tm1; }
            for (int a = 0; a < MAX_A; a++) {
                if (pm_a[a] <= 0.0) continue;
                int nM = M * (1 + a); double pn = pm * pm_a[a];
                if (nM <= CAP) nxt[nM] += pn; else { ntm += pn; ntex += pn * (double)nM; }
            }
        }
        memcpy(cur, nxt, sizeof(cur)); tm = ntm; tex = ntex;
    }
}

static void run_dp_up(int m, const int *th_vec, DPProfile *out) {
    static double cur[CAP + 1], nxt[CAP + 1];
    memset(cur, 0, sizeof(cur)); cur[1] = 1.0;
    memset(out, 0, sizeof(*out));
    double ey2 = 1.0, tm = 0.0, tex = 0.0;
    for (int s = 0; s < m; s++) {
        int p = PRIMES_11[s], th_num = th_vec[s], om_num = 1000 - th_num;
        double th_dn = div_dn((double)th_num, 1000.0), th_up = div_up((double)th_num, 1000.0);
        double om_dn = div_dn((double)om_num, 1000.0), den = (double)(p - 1);
        double tu[MAX_A + 1], qa = 1.0; tu[0] = 1.0;
        for (int a = 1; a <= MAX_A; a++) {
            qa = mul_dn(qa, (double)p);
            double v = div_up(1.0, mul_dn(om_dn, qa));
            tu[a] = (v < tu[a-1]) ? v : tu[a-1];
        }
        double pm_a[MAX_A];
        for (int a = 0; a < MAX_A; a++) { double d = sub_up(tu[a], tu[a+1]); pm_a[a] = (d > 0.0) ? d : 0.0; }
        double tA = tu[MAX_A], tm1 = mul_up(tA, add_up((double)(MAX_A + 2), div_up(1.0, den)));
        double em = add_up(1.0, div_up(1.0, mul_dn(den, om_dn)));
        double em2 = add_up(1.0, div_up((double)(3 * p - 1), mul_dn(mul_dn(den, den), om_dn)));
        out->C_quad = add_up(out->C_quad, div_up(ey2, mul_dn(mul_dn(mul_dn(4.0, th_dn), om_dn), mul_dn(den, den))));
        ey2 = mul_up(ey2, em2);
        if (tm > 0.0) out->lin = add_up(out->lin, div_up(div_up(tex, den), om_dn));
        double thd_dn = mul_dn(th_dn, den);
        for (int M = 1; M <= CAP; M++) {
            double pm = cur[M]; if (pm == 0.0) continue;
            double md = (double)M;
            if (mul_up(md, (double)MAX_X0) <= thd_dn) continue;
            double r1_up = div_up(md, den);
            if (r1_up > th_dn) out->L1 = add_up(out->L1, mul_up(pm, div_up(sub_up(r1_up, th_dn), om_dn)));
            int k = (int)floor(div_dn(thd_dn, md));
            int tl = (k - 1 < 1) ? 1 : (k - 1);
            int th2 = (k + 2 >= MAX_X0) ? (MAX_X0 - 1) : (k + 2);
            for (int t = tl; t <= th2; t++) {
                if (div_dn(mul_dn(md, (double)(t - 1)), den) >= th_up) continue;
                double uh_up = div_up(mul_up(md, (double)(t + 1)), den);
                double ul_up = div_up(mul_up(md, (double)(t - 1)), den);
                double um_dn = div_dn(mul_dn(md, (double)t), den);
                double fh = (uh_up > th_dn) ? div_up(sub_up(uh_up, th_dn), om_dn) : 0.0;
                double fl = (ul_up > th_dn) ? div_up(sub_up(ul_up, th_dn), om_dn) : 0.0;
                double fm = (um_dn > th_up) ? div_dn(sub_dn(um_dn, th_up), om_dn) : 0.0;
                double d2 = sub_up(add_up(fh, fl), mul_dn(2.0, fm));
                if (d2 > 0.0) out->D2[t] = add_up(out->D2[t], mul_up(pm, d2));
            }
        }
        memset(nxt, 0, sizeof(nxt));
        double ntm = tm, ntex = mul_up(tex, em);
        for (int M = 1; M <= CAP; M++) {
            double pm = cur[M]; if (pm == 0.0) continue;
            if (tA > 0.0) { ntm = add_up(ntm, mul_up(pm, tA)); ntex = add_up(ntex, mul_up(pm, mul_up((double)M, tm1))); }
            for (int a = 0; a < MAX_A; a++) {
                if (pm_a[a] <= 0.0) continue;
                int nM = M * (1 + a); double pn = mul_up(pm, pm_a[a]);
                if (nM <= CAP) nxt[nM] = add_up(nxt[nM], pn); else { ntm = add_up(ntm, pn); ntex = add_up(ntex, mul_up(pn, (double)nM)); }
            }
        }
        memcpy(cur, nxt, sizeof(cur)); tm = ntm; tex = ntex;
    }
    fesetround(FE_TONEAREST);
}

static double geo_sq_up(double qk1, double bf, int A) {
    double omr_dn = div_dn(bf - 1.0, bf);
    double r_up = div_up(1.0, bf);
    double t1 = (double)(A * A);
    double t2 = div_up(mul_up(2.0 * (double)A, r_up), omr_dn);
    double t3 = div_up(mul_up(r_up, add_up(1.0, r_up)), mul_dn(omr_dn, omr_dn));
    return mul_up(qk1, add_up(add_up(t1, t2), t3));
}

static double eval_fast(int v5_max, int v7_max, int b15, int x45, int b21, int x63,
                        const DPProfile *dp, const double p[5]) {
    static const int br[5] = {0, 0, 0, 1, 1};
    const int M = 5, nb = 2;
    int K5 = (v5_max > 10) ? 7 : v5_max;
    int K7 = (v7_max == 0) ? 0 : ((v7_max > 10) ? 5 : v7_max);
    double r5[5], r7[5], p5[5][10], p7[5][10], em2_5[5], em2_7[5], q5_t[5], q7_t[5];
    for (int x = 0; x < M; x++) {
        int d5 = 4 - (br[x] == b15) - (x == x45); r5[x] = 1.0 / d5;
        memset(p5[x], 0, sizeof(p5[x])); q5_t[x] = 0.0;
        if (v5_max == 1) { p5[x][0] = 1.0 - r5[x]; p5[x][1] = r5[x]; em2_5[x] = 1.0 + 3.0 * r5[x]; }
        else if (v5_max == 2) { p5[x][0] = 1.0 - r5[x]; p5[x][1] = r5[x]*0.75; p5[x][2] = r5[x]*0.25; em2_5[x] = 1.0 + r5[x]*4.25; }
        else {
            double qu[11], bfp = 1.0; qu[0] = 1.0;
            for (int b = 1; b <= K5 + 1; b++) { if (b > 1) bfp *= 4.0; qu[b] = 1.0 / (d5 * bfp); }
            for (int b = 0; b <= K5; b++) p5[x][b] = qu[b] - qu[b + 1];
            q5_t[x] = qu[K5 + 1]; em2_5[x] = 1.0 + r5[x] * (44.0 / 9.0);
        }
        memset(p7[x], 0, sizeof(p7[x])); q7_t[x] = 0.0;
        if (v7_max == 0) { r7[x] = 0.0; p7[x][0] = 1.0; em2_7[x] = 1.0; }
        else {
            int d7 = 6 - (br[x] == b21) - (x == x63); r7[x] = 1.0 / d7;
            if (v7_max == 1) { p7[x][0] = 1.0 - r7[x]; p7[x][1] = r7[x]; em2_7[x] = 1.0 + 3.0 * r7[x]; }
            else {
                double qu[11], bfp = 1.0; qu[0] = 1.0;
                for (int c = 1; c <= K7 + 1; c++) { if (c > 1) bfp *= 6.0; qu[c] = 1.0 / (d7 * bfp); }
                for (int c = 0; c <= K7; c++) p7[x][c] = qu[c] - qu[c + 1];
                q7_t[x] = qu[K7 + 1]; em2_7[x] = 1.0 + r7[x] * (102.0 / 25.0);
            }
        }
    }
    double s5_all = (v5_max == 1) ? 1.0 : ((v5_max == 2) ? 1.25 : 4.0/3.0);
    double s5_b2  = (v5_max == 1) ? 0.0 : ((v5_max == 2) ? 0.25 : 1.0/3.0);
    double s7_all = (v7_max == 0) ? 1.0 : ((v7_max == 1) ? 1.0 : 1.2);
    double s7_c2  = (v7_max <= 1) ? 0.0 : 0.2;
    double s57_all = (v7_max == 0) ? 0.0 : (s5_all * s7_all);

    double sb5[2]={0,0}, sb7[2]={0,0}, sb57[2]={0,0}, mp5=0, mp7=0, mp57=0;
    for (int x = 0; x < M; x++) {
        double t5 = p[x]*r5[x], t7 = p[x]*r7[x], t57 = t5*r7[x];
        sb5[br[x]] += t5; if (t5 > mp5) mp5 = t5;
        sb7[br[x]] += t7; if (t7 > mp7) mp7 = t7;
        sb57[br[x]] += t57; if (t57 > mp57) mp57 = t57;
    }
    double cond_mix = ((sb5[0]>sb5[1]?sb5[0]:sb5[1]) + mp5) * s5_b2
                    + ((sb7[0]>sb7[1]?sb7[0]:sb7[1]) + mp7) * s7_c2
                    + (sb57[0] + sb57[1] + (sb57[0]>sb57[1]?sb57[0]:sb57[1]) + mp57) * s57_all;
    double wbc[5][10][10];
    for (int x = 0; x < M; x++)
      for (int b = 0; b <= K5; b++)
        for (int c = 0; c <= K7; c++) wbc[x][b][c] = p[x] * p5[x][b] * p7[x][c];
    double cond_dp = 0.0;
    for (int t = 0; t < MAX_X0; t++) {
        double wt = (t == 0) ? (dp->L1 + dp->lin) : dp->D2[t];
        if (wt <= 0.0) continue;
        double sum_bc = 0.0;
        for (int b = 0; b <= K5; b++)
          for (int c = 0; c <= K7; c++) {
              int N = (1 + b) * (1 + c); if (3 * N <= t) continue;
              double best = 0.0;
              for (int A = 0; A < nb; A++)
                for (int x9 = 0; x9 < M; x9++) {
                    double tot = 0.0;
                    for (int x = 0; x < M; x++) {
                        int u = (1 + (br[x]==A) + (x==x9)) * N;
                        if (u > t) tot += wbc[x][b][c] * (double)(u - t);
                    }
                    if (tot > best) best = tot;
                }
              sum_bc += best;
          }
        cond_dp += wt * sum_bc;
    }
    double max_ov = 0.0;
    for (int b = 0; b <= K5; b++)
      for (int c = 0; c <= K7; c++) {
          int N = (1 + b) * (1 + c); if (3 * N <= MAX_X0) continue;
          double best = 0.0;
          for (int A = 0; A < nb; A++)
            for (int x9 = 0; x9 < M; x9++) {
                double tot = 0.0;
                for (int x = 0; x < M; x++) {
                    int u = (1 + (br[x]==A) + (x==x9)) * N;
                    if (u > MAX_X0) tot += wbc[x][b][c] * (double)(u * u);
                }
                if (tot > best) best = tot;
            }
          max_ov += best;
      }
    if (v5_max > 10 || v7_max > 10) {
        double best5 = 0.0, best7 = 0.0;
        for (int A = 0; A < nb; A++)
          for (int x9 = 0; x9 < M; x9++) {
              double t5 = 0.0, t7 = 0.0;
              for (int x = 0; x < M; x++) {
                  int m3 = 1 + (br[x]==A) + (x==x9), m32 = m3 * m3;
                  if (v5_max > 10) { double qk = q5_t[x], r = 0.25, omr = 0.75, A5 = K5 + 2; t5 += p[x] * qk * (A5*A5 + 2*A5*r/omr + r*(1+r)/(omr*omr)) * em2_7[x] * m32; }
                  if (v7_max > 10) { double qk = q7_t[x], r = 1.0/6.0, omr = 5.0/6.0, A7 = K7 + 2; t7 += p[x] * qk * (A7*A7 + 2*A7*r/omr + r*(1+r)/(omr*omr)) * em2_5[x] * m32; }
              }
              if (t5 > best5) best5 = t5;
              if (t7 > best7) best7 = t7;
          }
        max_ov += best5 + best7;
    }
    return cond_mix + cond_dp + dp->C_quad * max_ov;
}

static double eval_up(int v5_max, int v7_max, int b15, int x45, int b21, int x63,
                      const DPProfile *dp, const int p_num[5]) {
    static const int br[5] = {0, 0, 0, 1, 1};
    const int M = 5, nb = 2;
    int K5 = (v5_max > 10) ? 7 : v5_max;
    int K7 = (v7_max == 0) ? 0 : ((v7_max > 10) ? 5 : v7_max);
    double p_up[5];
    for (int x = 0; x < M; x++) p_up[x] = div_up((double)p_num[x], (double)P_SCALE);
    double r5[5], r7[5], p5[5][10], p7[5][10], em2_5[5], em2_7[5], q5_t[5], q7_t[5];
    for (int x = 0; x < M; x++) {
        int d5 = 4 - (br[x] == b15) - (x == x45); r5[x] = div_up(1.0, (double)d5);
        memset(p5[x], 0, sizeof(p5[x])); q5_t[x] = 0.0;
        if (v5_max == 1) { p5[x][0] = sub_up(1.0, div_dn(1.0, (double)d5)); p5[x][1] = r5[x]; em2_5[x] = add_up(1.0, mul_up(3.0, r5[x])); }
        else if (v5_max == 2) { p5[x][0] = sub_up(1.0, div_dn(1.0, (double)d5)); p5[x][1] = mul_up(r5[x], div_up(3.0, 4.0)); p5[x][2] = mul_up(r5[x], div_up(1.0, 4.0)); em2_5[x] = add_up(1.0, mul_up(r5[x], div_up(17.0, 4.0))); }
        else {
            double qu_up[11], qu_dn[11], bfp = 1.0; qu_up[0] = 1.0; qu_dn[0] = 1.0;
            for (int b = 1; b <= K5 + 1; b++) { if (b > 1) bfp = mul_up(bfp, 4.0); double dn = mul_dn((double)d5, bfp); qu_up[b] = div_up(1.0, dn); qu_dn[b] = div_dn(1.0, dn); }
            for (int b = 0; b <= K5; b++) p5[x][b] = sub_up(qu_up[b], qu_dn[b + 1]);
            q5_t[x] = qu_up[K5 + 1]; em2_5[x] = add_up(1.0, mul_up(r5[x], div_up(44.0, 9.0)));
        }
        memset(p7[x], 0, sizeof(p7[x])); q7_t[x] = 0.0;
        if (v7_max == 0) { r7[x] = 0.0; p7[x][0] = 1.0; em2_7[x] = 1.0; }
        else {
            int d7 = 6 - (br[x] == b21) - (x == x63); r7[x] = div_up(1.0, (double)d7);
            if (v7_max == 1) { p7[x][0] = sub_up(1.0, div_dn(1.0, (double)d7)); p7[x][1] = r7[x]; em2_7[x] = add_up(1.0, mul_up(3.0, r7[x])); }
            else {
                double qu_up[11], qu_dn[11], bfp = 1.0; qu_up[0] = 1.0; qu_dn[0] = 1.0;
                for (int c = 1; c <= K7 + 1; c++) { if (c > 1) bfp = mul_up(bfp, 6.0); double dn = mul_dn((double)d7, bfp); qu_up[c] = div_up(1.0, dn); qu_dn[c] = div_dn(1.0, dn); }
                for (int c = 0; c <= K7; c++) p7[x][c] = sub_up(qu_up[c], qu_dn[c + 1]);
                q7_t[x] = qu_up[K7 + 1]; em2_7[x] = add_up(1.0, mul_up(r7[x], div_up(102.0, 25.0)));
            }
        }
    }
    double s5_all = (v5_max == 1) ? 1.0 : ((v5_max == 2) ? div_up(5.0, 4.0) : div_up(4.0, 3.0));
    double s5_b2  = (v5_max == 1) ? 0.0 : ((v5_max == 2) ? div_up(1.0, 4.0) : div_up(1.0, 3.0));
    double s7_all = (v7_max == 0) ? 1.0 : ((v7_max == 1) ? 1.0 : div_up(6.0, 5.0));
    double s7_c2  = (v7_max <= 1) ? 0.0 : div_up(1.0, 5.0);
    double s57_all = (v7_max == 0) ? 0.0 : mul_up(s5_all, s7_all);

    double sb5[2]={0,0}, sb7[2]={0,0}, sb57[2]={0,0}, mp5=0, mp7=0, mp57=0;
    for (int x = 0; x < M; x++) {
        double t5 = mul_up(p_up[x], r5[x]), t7 = mul_up(p_up[x], r7[x]), t57 = mul_up(t5, r7[x]);
        sb5[br[x]] = add_up(sb5[br[x]], t5); if (t5 > mp5) mp5 = t5;
        sb7[br[x]] = add_up(sb7[br[x]], t7); if (t7 > mp7) mp7 = t7;
        sb57[br[x]] = add_up(sb57[br[x]], t57); if (t57 > mp57) mp57 = t57;
    }
    double m_b5 = add_up(sb5[0] > sb5[1] ? sb5[0] : sb5[1], mp5);
    double m_b7 = add_up(sb7[0] > sb7[1] ? sb7[0] : sb7[1], mp7);
    double m_b57 = add_up(add_up(add_up(sb57[0], sb57[1]), sb57[0] > sb57[1] ? sb57[0] : sb57[1]), mp57);
    double cond_mix = add_up(add_up(mul_up(m_b5, s5_b2), mul_up(m_b7, s7_c2)), mul_up(m_b57, s57_all));

    double wbc[5][10][10];
    for (int x = 0; x < M; x++)
      for (int b = 0; b <= K5; b++)
        for (int c = 0; c <= K7; c++) wbc[x][b][c] = mul_up(p_up[x], mul_up(p5[x][b], p7[x][c]));
    double cond_dp = 0.0;
    for (int t = 0; t < MAX_X0; t++) {
        double wt = (t == 0) ? add_up(dp->L1, dp->lin) : dp->D2[t];
        if (wt <= 0.0) continue;
        double sum_bc = 0.0;
        for (int b = 0; b <= K5; b++)
          for (int c = 0; c <= K7; c++) {
              int N = (1 + b) * (1 + c); if (3 * N <= t) continue;
              double best = 0.0;
              for (int A = 0; A < nb; A++)
                for (int x9 = 0; x9 < M; x9++) {
                    double tot = 0.0;
                    for (int x = 0; x < M; x++) {
                        int u = (1 + (br[x]==A) + (x==x9)) * N;
                        if (u > t) tot = add_up(tot, mul_up(wbc[x][b][c], (double)(u - t)));
                    }
                    if (tot > best) best = tot;
                }
              sum_bc = add_up(sum_bc, best);
          }
        cond_dp = add_up(cond_dp, mul_up(wt, sum_bc));
    }
    double max_ov = 0.0;
    for (int b = 0; b <= K5; b++)
      for (int c = 0; c <= K7; c++) {
          int N = (1 + b) * (1 + c); if (3 * N <= MAX_X0) continue;
          double best = 0.0;
          for (int A = 0; A < nb; A++)
            for (int x9 = 0; x9 < M; x9++) {
                double tot = 0.0;
                for (int x = 0; x < M; x++) {
                    int u = (1 + (br[x]==A) + (x==x9)) * N;
                    if (u > MAX_X0) tot = add_up(tot, mul_up(wbc[x][b][c], (double)(u * u)));
                }
                if (tot > best) best = tot;
            }
          max_ov = add_up(max_ov, best);
      }
    if (v5_max > 10 || v7_max > 10) {
        double best5 = 0.0, best7 = 0.0;
        for (int A = 0; A < nb; A++)
          for (int x9 = 0; x9 < M; x9++) {
              double t5 = 0.0, t7 = 0.0;
              for (int x = 0; x < M; x++) {
                  int m3 = 1 + (br[x]==A) + (x==x9); double m32 = (double)(m3 * m3);
                  if (v5_max > 10) t5 = add_up(t5, mul_up(mul_up(p_up[x], geo_sq_up(q5_t[x], 4.0, K5 + 2)), mul_up(em2_7[x], m32)));
                  if (v7_max > 10) t7 = add_up(t7, mul_up(mul_up(p_up[x], geo_sq_up(q7_t[x], 6.0, K7 + 2)), mul_up(em2_5[x], m32)));
              }
              if (t5 > best5) best5 = t5;
              if (t7 > best7) best7 = t7;
          }
        max_ov = add_up(max_ov, add_up(best5, best7));
    }
    double total = add_up(add_up(cond_mix, cond_dp), mul_up(dp->C_quad, max_ov));
    fesetround(FE_TONEAREST);
    return total;
}

static void find_witness_p(int v5, int v7, int b15, int x45, int b21, int x63, const DPProfile *dp, int p_num[5]) {
    double p[5] = {0.2, 0.2, 0.2, 0.2, 0.2};
    double best = eval_fast(v5, v7, b15, x45, b21, x63, dp, p);
    double steps[4] = {0.08, 0.03, 0.01, 0.002};
    for (int si = 0; si < 4; si++) {
        double st = steps[si]; int imp = 1, it = 0;
        while (imp && it < 20) {
            imp = 0; it++;
            for (int i = 0; i < 5; i++)
              for (int j = 0; j < 5; j++) {
                  if (i == j || p[i] < st - 1e-12) continue;
                  p[i] -= st; p[j] += st;
                  double v = eval_fast(v5, v7, b15, x45, b21, x63, dp, p);
                  if (v < best) { best = v; imp = 1; } else { p[i] += st; p[j] -= st; }
              }
        }
    }
    int sum = 0;
    for (int i = 0; i < 5; i++) { p_num[i] = (int)llround(p[i] * P_SCALE); if (p_num[i] < 0) p_num[i] = 0; sum += p_num[i]; }
    int mi = 0; for (int i = 1; i < 5; i++) if (p_num[i] > p_num[mi]) mi = i;
    p_num[mi] += (P_SCALE - sum);
}

typedef struct {
    const char *id;
    const char *profile;
    int v5_max, v7_max;
    int m, omega_lb;
    const int *th_vec;
} TheoremSpec;

static void run_theorem(const TheoremSpec *spec, FILE *jf, int *first_entry) {
    /* Verify DLLY Lemma 2.1 constraint: 0 < theta_s <= 0.50 */
    for (int s = 0; s < spec->m; s++) {
        if (spec->th_vec[s] <= 0 || spec->th_vec[s] > 500) {
            fprintf(stderr, "ERROR: th_vec[%d]=%d violates (0, 500]\n", s, spec->th_vec[s]);
            exit(2);
        }
    }
    DPProfile dp_fast, dp_up;
    run_dp_fast(spec->m, spec->th_vec, &dp_fast);
    run_dp_up(spec->m, spec->th_vec, &dp_up);

    double max_ub = 0.0; int fails = 0, count = 0;
    int wb15=0, wx45=0, wb21=0, wx63=0;
    int b21_lim = (spec->v7_max == 0) ? 1 : 2;
    int x63_lim = (spec->v7_max == 0) ? 1 : 5;
    for (int b15 = 0; b15 < 2; b15++)
      for (int x45 = 0; x45 < 5; x45++)
        for (int b21 = 0; b21 < b21_lim; b21++)
          for (int x63 = 0; x63 < x63_lim; x63++) {
              int p_num[5];
              find_witness_p(spec->v5_max, spec->v7_max, b15, x45, b21, x63, &dp_fast, p_num);
              double ub = eval_up(spec->v5_max, spec->v7_max, b15, x45, b21, x63, &dp_up, p_num);
              if (ub >= 1.0) fails++;
              if (ub > max_ub) { max_ub = ub; wb15=b15; wx45=x45; wb21=b21; wx63=x63; }
              if (!(*first_entry)) fprintf(jf, ",\n");
              *first_entry = 0;
              fprintf(jf, "    {\"id\":\"%s\",\"profile\":\"%s\",\"v5_max\":%d,\"v7_max\":%d,\"m\":%d,\"omega_lb\":%d,\"th_vec\":[",
                      spec->id, spec->profile, spec->v5_max, spec->v7_max, spec->m, spec->omega_lb);
              for (int s = 0; s < spec->m; s++) fprintf(jf, "%s%d", s ? "," : "", spec->th_vec[s]);
              fprintf(jf, "],\"b15\":%d,\"x45\":%d,\"b21\":%d,\"x63\":%d,"
                          "\"p_num\":[%d,%d,%d,%d,%d],\"c_ub\":%.17g}",
                      b15, x45, b21, x63,
                      p_num[0], p_num[1], p_num[2], p_num[3], p_num[4], ub);
              count++;
          }
    printf("[%s] %-23s | m=%2d (p<=%3d) => om>=%2d | cfgs=%3d | FAILS=%2d | max_FE_UP=%.8f | worst=(%d,%d,%d,%d) | %s\n",
           fails == 0 ? "PASS" : "FAIL", spec->id, spec->m, PRIMES_11[spec->m - 1], spec->omega_lb,
           count, fails, max_ub, wb15, wx45, wb21, wx63,
           fails == 0 ? "CANDIDATE_PENDING_A_AUDIT" : "BARRIER_FAIL");
    fflush(stdout);
}

int main(void) {
    clock_t t0 = clock();
    FILE *jf = fopen("artifacts/file_generation/ttl=63d/intermediate/stage23_witnesses_17g.json", "w");
    if (!jf) { perror("fopen"); return 1; }
    fprintf(jf, "{\n  \"scale\": %d,\n  \"witnesses\": [\n", P_SCALE);
    int first_entry = 1;

    static const int th_21_35[35] = {300,332,315,332,360,287,400,332,350,382,350,387,415,402,365,382,445,412,395,412,500,482,470,452,445,432,500,495,475,500,490,500,500,500,500};
    static const int th_21_36[36] = {300,332,310,332,360,287,400,332,300,382,350,347,415,402,365,347,445,412,390,412,500,482,470,452,445,432,500,495,475,500,490,500,500,500,500,500};
    static const int th_22_13[13] = {285,335,375,335,365,430,400,445,450,500,500,465,500};
    static const int th_22_14[14] = {285,335,375,335,365,430,400,445,450,500,500,465,500,500};
    static const int th_inf_10[10] = {300,335,375,335,410,430,400,500,500,500};
    static const int th_inf_11[11] = {300,335,375,335,365,430,400,445,500,500,500};

    TheoremSpec specs[] = {
        /* (2, 1, *) — BOTH 7|Q (omega = m + 4) AND 7∤Q (omega = m + 3) */
        {"B-22-FJ-21-39-7DIV",   "(2,1,*),7|Q",        1, 99, 35, 39, th_21_35},
        {"B-22-FJ-21-39-NO7",    "(2,1,*),7∤Q",        1,  0, 36, 39, th_21_36},
        {"B-22-FJ-21-40-7DIV",   "(2,1,*),7|Q",        1, 99, 36, 40, th_21_36},
        /* (2, 2, *) — BOTH 7|Q (omega = m + 4) AND 7∤Q (omega = m + 3) */
        {"B-22-FJ-22-17-7DIV",   "(2,2,*),7|Q",        2, 99, 13, 17, th_22_13},
        {"B-22-FJ-22-17-NO7",    "(2,2,*),7∤Q",        2,  0, 14, 17, th_22_14},
        /* (v3=2, 5|Q) — BOTH 7|Q (omega = m + 4) AND 7∤Q (omega = m + 3) */
        {"B-22-FJ-2INF-14-7DIV", "v3=2,5|Q,7|Q",      99, 99, 10, 14, th_inf_10},
        {"B-22-FJ-2INF-14-NO7",  "v3=2,5|Q,7∤Q",      99,  0, 11, 14, th_inf_11},
        {"B-22-FJ-2INF-15-7DIV", "v3=2,5|Q,7|Q",      99, 99, 11, 15, th_inf_11},
    };
    int nspecs = (int)(sizeof(specs) / sizeof(specs[0]));
    printf("=== STAGE 22 BRANCH B — CERTIFIER (FULL PER-SLOT theta_s <= 0.50, EXACT geo_sq, BOTH 7|Q [m+4] & 7∤Q [m+3]) ===\n");
    for (int i = 0; i < nspecs; i++) run_theorem(&specs[i], jf, &first_entry);
    fprintf(jf, "\n  ]\n}\n");
    fclose(jf);
    printf("Total CPU time: %.2f s\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
