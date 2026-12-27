/* Sums over the diagrams with three loops, without separating identities and fields. C with OpenMP.

   Usage:  three_loops BOARD.bin classes.txt OUTPUT.json [orbits]
           orbits = 1 (default): the outer vertex A, if it is a site, runs over one cell of each orbit of the symmetry
           group of the board; orbits = 0: complete sum.

   Notation of Appendix A of the paper. The two columns of the pairing table (6) are added before summing, so a pair has
   the matrix d - I = -G+ between two sites, G+ between a site and a knot, and d between two knots. For each class:
     - site vertex of degree g: sum over the cells z and over the ordered g-tuples of different families of lines, with
       weight P_z;
     - knot k_j: all its ports on the same line k, summed over k (its weight is in the weight of the class);
     - mark x: vector f, equal to 1/(2n) on rows and columns. In the pairings it counts as a site.
   Plan: the mark is absorbed by its neighbor. Two outer vertices A and B are chosen and their states run in pairs. The
   other vertices (one or two) are eliminated first, in dense factors with at most three axes, indexed by the lines at the
   ports of A and B. If two inner vertices are joined by one edge, one of them leaves it open, the other one has it
   multiplied by its matrix, and they are contracted by a scalar product of length K. If they are joined by two edges they
   form one factor with two axes.

   Compile: gcc -O3 -march=native -fopenmp three_loops.c -o three_loops -lm      (Windows: cl /O2 /openmp three_loops.c)
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static double reloj(void) {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return 0.0;
#endif
}

/* ------------------------------------------------------------------ system */
static int N, L, K, NB, NULO;
static double WREG = 1.0;
static double *P, *Gp, *Cm, *Dm, *fv, *hC, *hG;
static int *lin;
static int norb;
static int *orep;
static double *omul;
static int *csr_ini[4], *csr_cas[4];
static int nperm[5];
static int perms[5][24][4];

static void error(const char *m) { fprintf(stderr, "error: %s\n", m); exit(1); }

static void *reserva(size_t n) {
    void *p = calloc(n, 1);
    if (!p && n) error("memory");
    return p;
}

static void lee(void *p, size_t t, size_t n, FILE *f) { if (fread(p, t, n, f) != n) error("reading"); }

static void carga(const char *ruta) {
    FILE *f = fopen(ruta, "rb");
    char mag[4];
    int cab[6], i, X, g;
    if (!f) error("the board file cannot be opened");
    lee(mag, 1, 4, f);
    if (memcmp(mag, "MT3", 3) != 0) error("format");
    lee(cab, 4, 6, f);
    N = cab[1]; L = cab[2]; K = cab[3]; NB = cab[4]; NULO = cab[5];
    P = reserva(sizeof(double) * N);
    lin = reserva(sizeof(int) * (size_t)N * L);
    Gp = reserva(sizeof(double) * (size_t)K * K);
    fv = reserva(sizeof(double) * K);
    lee(P, 8, N, f);
    lee(lin, 4, (size_t)N * L, f);
    lee(Gp, 8, (size_t)K * K, f);
    lee(fv, 8, K, f);
    lee(&norb, 4, 1, f);
    orep = reserva(sizeof(int) * norb);
    omul = reserva(sizeof(double) * norb);
    lee(orep, 4, norb, f);
    lee(omul, 8, norb, f);
    fclose(f);
    if (NULO && WREG != 1.0) {
        /* e = (+1 on rows 0..n-1, -1 on columns n..2n-1)/sqrt(2n): checks that G+ e = 0 */
        double *em = reserva(sizeof(double) * K), mx = 0.0, a = 1.0 / WREG - 1.0;
        int j;
        for (i = 0; i < NB; i++) { em[i] = 1.0 / sqrt(2.0 * NB); em[NB + i] = -1.0 / sqrt(2.0 * NB); }
        for (i = 0; i < K; i++) {
            double t = 0.0;
            for (j = 0; j < K; j++) t += Gp[(size_t)i * K + j] * em[j];
            if (fabs(t) > mx) mx = fabs(t);
        }
        if (mx > 1e-9) error("the null vector fails in this file");
        for (i = 0; i < K; i++) for (j = 0; j < K; j++) Gp[(size_t)i * K + j] += a * em[i] * em[j];
        free(em);
    }
    Cm = reserva(sizeof(double) * (size_t)K * K);
    Dm = reserva(sizeof(double) * (size_t)K * K);
    for (i = 0; i < K * K; i++) { Cm[i] = -Gp[i]; Dm[i] = -Gp[i]; }
    for (i = 0; i < K; i++) Dm[(size_t)i * K + i] += 1.0;
    hC = reserva(sizeof(double) * K);
    hG = reserva(sizeof(double) * K);
    for (i = 0; i < K; i++) {
        int m;
        double a = 0.0, b = 0.0;
        for (m = 0; m < K; m++) { a += fv[m] * Cm[(size_t)m * K + i]; b += fv[m] * Gp[(size_t)m * K + i]; }
        hC[i] = a; hG[i] = b;
    }
    /* cells on each line of each family */
    for (X = 0; X < L; X++) {
        int *cnt = reserva(sizeof(int) * (K + 1));
        int z;
        for (z = 0; z < N; z++) cnt[lin[(size_t)z * L + X] + 1]++;
        for (i = 0; i < K; i++) cnt[i + 1] += cnt[i];
        csr_ini[X] = reserva(sizeof(int) * (K + 1));
        memcpy(csr_ini[X], cnt, sizeof(int) * (K + 1));
        csr_cas[X] = reserva(sizeof(int) * (N > 0 ? N : 1));
        {
            int *pos = reserva(sizeof(int) * K);
            memcpy(pos, cnt, sizeof(int) * K);
            for (z = 0; z < N; z++) { int l = lin[(size_t)z * L + X]; csr_cas[X][pos[l]++] = z; }
            free(pos);
        }
        free(cnt);
    }
    /* ordered g-tuples of different families */
    for (g = 1; g <= 4; g++) {
        int a[4], cuenta = 0;
        nperm[g] = 0;
        if (g > L) continue;
        for (a[0] = 0; a[0] < L; a[0]++)
            for (a[1] = 0; a[1] < (g > 1 ? L : 1); a[1]++)
                for (a[2] = 0; a[2] < (g > 2 ? L : 1); a[2]++)
                    for (a[3] = 0; a[3] < (g > 3 ? L : 1); a[3]++) {
                        int ok = 1, u, w;
                        for (u = 0; u < g; u++) for (w = u + 1; w < g; w++) if (a[u] == a[w]) ok = 0;
                        if (!ok) continue;
                        for (u = 0; u < g; u++) perms[g][cuenta][u] = a[u];
                        cuenta++;
                    }
        nperm[g] = cuenta;
    }
}

/* ------------------------------------------------------------------ classes */
#define MAXV 6
#define MAXL 6
enum { K_SELF = 0, K_UNA = 1, K_ARI = 2 };

typedef struct {
    char patron[32];
    int idx, nv, ne;
    long long pnum, pden;
    char vtxt[MAXV][8];
    int vt[MAXV], vg[MAXV];     /* vt: 0 knot, 1 site, 2 mark */
    int eu[16], ew[16];
} ClaseTxt;

typedef struct {
    int nv;
    int vt[4], vg[4];
    int nleg[4];
    int kind[4][MAXL];
    int otro_v[4][MAXL], otro_l[4][MAXL];
    const double *mat[4][MAXL];   /* matrix of the edge (or of the loop at one vertex) */
    const double *vec[4][MAXL];   /* vector of a port with one end absorbed */
} Clase;

static const double *matriz(int ta, int tb) {
    int ka = (ta == 0), kb = (tb == 0);
    if (ka && kb) return Dm;
    if (!ka && !kb) return Cm;
    return Gp;
}

/* Builds the ports from the text of the class (assigned in the order of the edges) and absorbs the mark. */
static void arma(const ClaseTxt *t, Clase *c) {
    int usadas[MAXV] = {0}, legv[16][2], legl[16][2];
    int mapa[MAXV], e, v, nv = 0;
    int xv = -1;
    int kind[MAXV][MAXL], ov[MAXV][MAXL], ol[MAXV][MAXL];
    const double *mt[MAXV][MAXL];
    const double *vc[MAXV][MAXL];
    memset(c, 0, sizeof(*c));
    for (e = 0; e < t->ne; e++) {
        int u = t->eu[e], w = t->ew[e];
        legv[e][0] = u; legl[e][0] = usadas[u]++;
        legv[e][1] = w; legl[e][1] = usadas[w]++;
    }
    for (v = 0; v < t->nv; v++) {
        int deg = (t->vt[v] == 2) ? 1 : t->vg[v];
        if (usadas[v] != deg) error("degree");
    }
    for (e = 0; e < t->ne; e++) {
        int u = legv[e][0], lu = legl[e][0], w = legv[e][1], lw = legl[e][1];
        const double *M = matriz(t->vt[u], t->vt[w]);
        if (u == w) {
            kind[u][lu] = K_SELF; ov[u][lu] = u; ol[u][lu] = lw; mt[u][lu] = M;
            kind[u][lw] = K_SELF; ov[u][lw] = u; ol[u][lw] = lu; mt[u][lw] = M;
        } else {
            kind[u][lu] = K_ARI; ov[u][lu] = w; ol[u][lu] = lw; mt[u][lu] = M;
            kind[w][lw] = K_ARI; ov[w][lw] = u; ol[w][lw] = lu; mt[w][lw] = M;
        }
    }
    for (v = 0; v < t->nv; v++) if (t->vt[v] == 2) xv = v;
    if (xv >= 0) {
        int w = ov[xv][0], lw = ol[xv][0];
        if (w == xv) error("mark with itself");
        kind[w][lw] = K_UNA;
        vc[w][lw] = (t->vt[w] == 0) ? hG : hC;
    }
    for (v = 0; v < t->nv; v++) {
        if (v == xv) { mapa[v] = -1; continue; }
        mapa[v] = nv++;
    }
    if (nv > 4) error("more than four vertices");
    c->nv = nv;
    for (v = 0; v < t->nv; v++) {
        int a = mapa[v], l;
        if (a < 0) continue;
        c->vt[a] = t->vt[v]; c->vg[a] = t->vg[v]; c->nleg[a] = t->vg[v];
        for (l = 0; l < t->vg[v]; l++) {
            c->kind[a][l] = kind[v][l];
            c->mat[a][l] = (kind[v][l] == K_UNA) ? NULL : mt[v][l];
            c->vec[a][l] = (kind[v][l] == K_UNA) ? vc[v][l] : NULL;
            if (kind[v][l] == K_ARI || kind[v][l] == K_SELF) { c->otro_v[a][l] = mapa[ov[v][l]]; c->otro_l[a][l] = ol[v][l]; }
        }
    }
}

/* ------------------------------------------------------------------ states */
typedef struct {
    int n;           /* number of states */
    int nl;          /* ports */
    int *ln;         /* lines: n x nl */
    double *w;       /* local weight (P_z or 1, times loops at the vertex, absorbed ports and multiplicity of the orbit) */
} Estados;

static double local(const Clase *c, int v, const int *ln) {
    double s = 1.0;
    int l;
    for (l = 0; l < c->nleg[v]; l++) {
        if (c->kind[v][l] == K_SELF && c->otro_l[v][l] > l) s *= c->mat[v][l][(size_t)ln[l] * K + ln[c->otro_l[v][l]]];
        else if (c->kind[v][l] == K_UNA) s *= c->vec[v][l][ln[l]];
    }
    return s;
}

static void estados(const Clase *c, int v, int usar_orbitas, Estados *E) {
    int g = c->vg[v], nl = c->nleg[v], i;
    E->nl = nl;
    if (c->vt[v] == 0) {
        E->n = K;
        E->ln = reserva(sizeof(int) * (size_t)K * nl);
        E->w = reserva(sizeof(double) * K);
        for (i = 0; i < K; i++) {
            int l;
            for (l = 0; l < nl; l++) E->ln[(size_t)i * nl + l] = i;
            E->w[i] = local(c, v, E->ln + (size_t)i * nl);
        }
        return;
    }
    {
        int nz = usar_orbitas ? norb : N, p, o;
        E->n = nz * nperm[g];
        E->ln = reserva(sizeof(int) * (size_t)E->n * nl);
        E->w = reserva(sizeof(double) * E->n);
        for (o = 0; o < nz; o++) {
            int z = usar_orbitas ? orep[o] : o;
            double m = usar_orbitas ? omul[o] : 1.0;
            for (p = 0; p < nperm[g]; p++) {
                int s = o * nperm[g] + p, l;
                for (l = 0; l < nl; l++) E->ln[(size_t)s * nl + l] = lin[(size_t)z * L + perms[g][p][l]];
                E->w[s] = m * P[z] * local(c, v, E->ln + (size_t)s * nl);
            }
        }
    }
}

static void libera(Estados *E) { free(E->ln); free(E->w); }

/* ------------------------------------------------------------------ dense factors */
/* Port of a factor: the port `leg` of the vertex. Mode 0: multiplied by its matrix (index = line at the other end,
   weight M[line][index]). Mode 1: open (index = line of the port itself). */
typedef struct { int leg, modo; const double *M; } PataF;

static size_t potencia(int r) { size_t s = 1; int i; for (i = 0; i < r; i++) s *= (size_t)K; return s; }

/* Contracts the axis `eje` (of r axes) of the tensor T with the matrix M: R[..i..] = sum_l T[..l..] M[l][i]. */
static double *contrae_eje(const double *T, int r, int eje, const double *M) {
    size_t A = potencia(eje), B = potencia(r - eje - 1), tot = potencia(r);
    double *R = reserva(sizeof(double) * tot);
    int pa;
#pragma omp parallel for schedule(dynamic)
    for (pa = 0; pa < (int)(A * K); pa++) {
        int a = pa / K, i = pa % K, l;
        size_t b;
        double *ro = R + ((size_t)a * K + i) * B;
        for (l = 0; l < K; l++) {
            double m = M[(size_t)l * K + i];
            const double *ti = T + ((size_t)a * K + l) * B;
            if (m == 0.0) continue;
            for (b = 0; b < B; b++) ro[b] += m * ti[b];
        }
    }
    return R;
}

/* Factor of an inner vertex over the ports pf[0..r-1] (the last axis is the fastest). */
static double *factor(const Clase *c, int v, int r, const PataF *pf) {
    size_t tot = potencia(r);
    int piv = -1, j, nd = 0;
    double *T = reserva(sizeof(double) * tot);
    size_t st[3];
    for (j = 0; j < r; j++) st[j] = potencia(r - j - 1);
    for (j = 0; j < r; j++) if (pf[j].modo == 0) { piv = j; nd++; }
    if (piv < 0) piv = 0;           /* all open: grouped by the first one */
    if (c->vt[v] == 0) {
        /* knot: state = line k (all the ports on k) */
        int k;
        int nabiertas = 0;
        for (j = 0; j < r; j++) if (pf[j].modo == 1) nabiertas++;
        if (r == 0) {
            for (k = 0; k < K; k++) {
                int ln[MAXL], jj;
                for (jj = 0; jj < c->nleg[v]; jj++) ln[jj] = k;
                T[0] += local(c, v, ln);
            }
            return T;
        }
        if (nabiertas > 0) {
#pragma omp parallel for schedule(static)
            for (k = 0; k < K; k++) {
                int ln[MAXL], jj, i0, i1;
                double s;
                size_t base = 0;
                for (jj = 0; jj < c->nleg[v]; jj++) ln[jj] = k;
                s = local(c, v, ln);
                if (s == 0.0) continue;
                for (jj = 0; jj < r; jj++) if (pf[jj].modo == 1) base += (size_t)k * st[jj];
                {
                    int dl[3], m = 0;
                    for (jj = 0; jj < r; jj++) if (pf[jj].modo == 0) dl[m++] = jj;
                    if (m == 0) T[base] += s;
                    else if (m == 1) {
                        const double *r0 = pf[dl[0]].M + (size_t)k * K;
                        for (i0 = 0; i0 < K; i0++) T[base + (size_t)i0 * st[dl[0]]] += s * r0[i0];
                    } else {
                        const double *r0 = pf[dl[0]].M + (size_t)k * K, *r1 = pf[dl[1]].M + (size_t)k * K;
                        for (i0 = 0; i0 < K; i0++)
                            for (i1 = 0; i1 < K; i1++)
                                T[base + (size_t)i0 * st[dl[0]] + (size_t)i1 * st[dl[1]]] += s * r0[i0] * r1[i1];
                    }
                }
            }
            return T;
        }
        /* all multiplied: shared out by the first index */
        {
            int i0;
            double *s = reserva(sizeof(double) * K);
            for (k = 0; k < K; k++) {
                int ln[MAXL], jj;
                for (jj = 0; jj < c->nleg[v]; jj++) ln[jj] = k;
                s[k] = local(c, v, ln);
            }
#pragma omp parallel for schedule(dynamic)
            for (i0 = 0; i0 < K; i0++) {
                int kk, i1, i2;
                for (kk = 0; kk < K; kk++) {
                    double a = s[kk] * pf[0].M[(size_t)kk * K + i0];
                    if (a == 0.0) continue;
                    if (r == 1) T[i0] += a;
                    else if (r == 2) {
                        const double *r1 = pf[1].M + (size_t)kk * K;
                        double *o = T + (size_t)i0 * K;
                        for (i1 = 0; i1 < K; i1++) o[i1] += a * r1[i1];
                    } else {
                        const double *r1 = pf[1].M + (size_t)kk * K, *r2 = pf[2].M + (size_t)kk * K;
                        for (i1 = 0; i1 < K; i1++) {
                            double b = a * r1[i1];
                            double *o = T + ((size_t)i0 * K + i1) * K;
                            if (b == 0.0) continue;
                            for (i2 = 0; i2 < K; i2++) o[i2] += b * r2[i2];
                        }
                    }
                }
            }
            free(s);
            return T;
        }
    }
    /* site: the states are grouped by the line of the pivot port; the other matrices are applied state by state */
    {
        int g = c->vg[v], l;
        int dl[3], m = 0, jj;
        for (jj = 0; jj < r; jj++) if (pf[jj].modo == 0 && jj != piv) dl[m++] = jj;
#pragma omp parallel for schedule(dynamic)
        for (l = 0; l < K; l++) {
            int p, q, ln[MAXL], i0, i1, u;
            for (p = 0; p < nperm[g]; p++) {
                int X = perms[g][p][pf[piv].leg];
                for (q = csr_ini[X][l]; q < csr_ini[X][l + 1]; q++) {
                    int z = csr_cas[X][q];
                    double s;
                    size_t base;
                    for (u = 0; u < c->nleg[v]; u++) ln[u] = lin[(size_t)z * L + perms[g][p][u]];
                    s = P[z] * local(c, v, ln);
                    if (s == 0.0) continue;
                    base = (size_t)l * st[piv];
                    for (u = 0; u < r; u++) if (pf[u].modo == 1 && u != piv) base += (size_t)ln[pf[u].leg] * st[u];
                    if (m == 0) T[base] += s;
                    else if (m == 1) {
                        const double *r0 = pf[dl[0]].M + (size_t)ln[pf[dl[0]].leg] * K;
                        size_t s0 = st[dl[0]];
                        for (i0 = 0; i0 < K; i0++) T[base + (size_t)i0 * s0] += s * r0[i0];
                    } else {
                        const double *r0 = pf[dl[0]].M + (size_t)ln[pf[dl[0]].leg] * K;
                        const double *r1 = pf[dl[1]].M + (size_t)ln[pf[dl[1]].leg] * K;
                        size_t s0 = st[dl[0]], s1 = st[dl[1]];
                        for (i0 = 0; i0 < K; i0++) {
                            double a = s * r0[i0];
                            if (a == 0.0) continue;
                            for (i1 = 0; i1 < K; i1++) T[base + (size_t)i0 * s0 + (size_t)i1 * s1] += a * r1[i1];
                        }
                    }
                }
            }
        }
        if (pf[piv].modo == 0) {
            double *R = contrae_eje(T, r, piv, pf[piv].M);
            free(T);
            return R;
        }
        return T;
    }
}

/* Joint factor of two inner vertices C and D joined by two edges: F[x][y], x = line at the other end of the free port
   of C, y = that of D. */
static double *factor_conjunto(const Clase *c, int C, int D) {
    int libC = -1, libD = -1, eC[2], eD[2], ne = 0, l;
    PataF pf[3];
    double *FC, *T, *F;
    int gD = c->vg[D];
    for (l = 0; l < c->nleg[C]; l++) {
        if (c->kind[C][l] == K_ARI && c->otro_v[C][l] == D) { eC[ne] = l; eD[ne] = c->otro_l[C][l]; ne++; }
        else if (c->kind[C][l] == K_ARI) libC = l;
    }
    for (l = 0; l < c->nleg[D]; l++) if (c->kind[D][l] == K_ARI && c->otro_v[D][l] != C) libD = l;
    if (ne != 2 || libC < 0 || libD < 0) error("joint factor");
    pf[0].leg = eC[0]; pf[0].modo = 0; pf[0].M = c->mat[C][eC[0]];
    pf[1].leg = eC[1]; pf[1].modo = 0; pf[1].M = c->mat[C][eC[1]];
    pf[2].leg = libC; pf[2].modo = 0; pf[2].M = c->mat[C][libC];
    FC = factor(c, C, 3, pf);
    T = reserva(sizeof(double) * (size_t)K * K);   /* T[l][x], l = line of the free port of D */
    if (c->vt[D] == 0) {
        int k;
#pragma omp parallel for schedule(static)
        for (k = 0; k < K; k++) {
            int ln[MAXL], u, x;
            double s;
            for (u = 0; u < c->nleg[D]; u++) ln[u] = k;
            s = local(c, D, ln);
            if (s == 0.0) continue;
            for (x = 0; x < K; x++) T[(size_t)k * K + x] += s * FC[((size_t)k * K + k) * K + x];
        }
    } else {
#pragma omp parallel for schedule(dynamic)
        for (l = 0; l < K; l++) {
            int p, q, ln[MAXL], u, x;
            for (p = 0; p < nperm[gD]; p++) {
                int X = perms[gD][p][libD];
                for (q = csr_ini[X][l]; q < csr_ini[X][l + 1]; q++) {
                    int z = csr_cas[X][q];
                    double s;
                    const double *fr;
                    for (u = 0; u < c->nleg[D]; u++) ln[u] = lin[(size_t)z * L + perms[gD][p][u]];
                    s = P[z] * local(c, D, ln);
                    if (s == 0.0) continue;
                    fr = FC + ((size_t)ln[eD[0]] * K + ln[eD[1]]) * K;
                    for (x = 0; x < K; x++) T[(size_t)l * K + x] += s * fr[x];
                }
            }
        }
    }
    free(FC);
    /* F[x][y] = sum_l T[l][x] M[l][y] */
    F = reserva(sizeof(double) * (size_t)K * K);
    {
        const double *M = c->mat[D][libD];
        int x;
#pragma omp parallel for schedule(static)
        for (x = 0; x < K; x++) {
            int ll, y;
            for (ll = 0; ll < K; ll++) {
                double a = T[(size_t)ll * K + x];
                if (a == 0.0) continue;
                for (y = 0; y < K; y++) F[(size_t)x * K + y] += a * M[(size_t)ll * K + y];
            }
        }
    }
    free(T);
    return F;
}

/* ------------------------------------------------------------------ evaluation of one class */
typedef struct {
    double *F;          /* dense factor */
    int r;
    int qv[3], ql[3];   /* for each axis: outer vertex (0 = A, 1 = B) and port */
    int esc;            /* 1 for the open factor of a pair with scalar product (last axis = open line) */
} FactorExt;

static int aridad_hacia(const Clase *c, int v, int a, int b) {
    int l, r = 0;
    for (l = 0; l < c->nleg[v]; l++) if (c->kind[v][l] == K_ARI && (c->otro_v[v][l] == a || c->otro_v[v][l] == b)) r++;
    return r;
}

static int aristas_entre(const Clase *c, int u, int w) {
    int l, r = 0;
    for (l = 0; l < c->nleg[u]; l++) if (c->kind[u][l] == K_ARI && c->otro_v[u][l] == w) r++;
    return r;
}

static double nestados(const Clase *c, int v, int orb) {
    if (c->vt[v] == 0) return K;
    return (double)(orb ? norb : N) * nperm[c->vg[v]];
}

/* Builds the ports of the factor of v towards the outer vertices A, B (multiplied, in the order of the ports) and, if
   dot >= 0, adds at the end the port towards the inner vertex `dot` (open if abierta = 1, multiplied if 0). */
static int patas_factor(const Clase *c, int v, int A, int B, int dot, int abierta, PataF *pf, int *qv, int *ql) {
    int l, r = 0;
    for (l = 0; l < c->nleg[v]; l++) {
        if (c->kind[v][l] != K_ARI) continue;
        if (c->otro_v[v][l] == A || c->otro_v[v][l] == B) {
            pf[r].leg = l; pf[r].modo = 0; pf[r].M = c->mat[v][l];
            qv[r] = (c->otro_v[v][l] == A) ? 0 : 1; ql[r] = c->otro_l[v][l];
            r++;
        }
    }
    if (dot >= 0) {
        for (l = 0; l < c->nleg[v]; l++) {
            if (c->kind[v][l] == K_ARI && c->otro_v[v][l] == dot) {
                pf[r].leg = l; pf[r].modo = abierta ? 1 : 0; pf[r].M = c->mat[v][l];
                qv[r] = -1; ql[r] = -1;
                r++;
            }
        }
    }
    return r;
}

static double evalua(const Clase *c, int usar_orb) {
    int nv = c->nv;
    if (nv == 1) {
        Estados E;
        double s = 0.0;
        int i;
        estados(c, 0, usar_orb, &E);
        for (i = 0; i < E.n; i++) s += E.w[i];
        libera(&E);
        return s;
    }
    {
        /* choice of the plan: outer vertices A, B; the others are inner */
        int A = -1, B = -1, a, b, mejorA = -1, mejorB = -1;
        double mejor = 1e300;
        int inner[2], ni = 0, i;
        for (a = 0; a < nv; a++)
            for (b = 0; b < nv; b++) {
                double coste;
                int in[2], m = 0, v, ok = 1;
                if (a == b) continue;
                for (v = 0; v < nv; v++) if (v != a && v != b) in[m++] = v;
                if (m == 1 && aridad_hacia(c, in[0], a, b) > 3) ok = 0;
                if (m == 2) {
                    int e = aristas_entre(c, in[0], in[1]);
                    int r0 = aridad_hacia(c, in[0], a, b), r1 = aridad_hacia(c, in[1], a, b);
                    if (e == 0 && (r0 > 3 || r1 > 3)) ok = 0;
                    if (e == 1 && (r0 + 1 > 3 || r1 + 1 > 3)) ok = 0;
                    if (e == 2 && (r0 != 1 || r1 != 1)) ok = 0;
                    if (e > 2) ok = 0;
                }
                if (!ok) continue;
                coste = nestados(c, a, 1) * nestados(c, b, 0);
                if (m == 2 && aristas_entre(c, in[0], in[1]) == 1) coste *= (1.0 + K);
                if (coste < mejor) { mejor = coste; mejorA = a; mejorB = b; }
            }
        if (mejorA < 0) error("no plan");
        A = mejorA; B = mejorB;
        for (i = 0; i < nv; i++) if (i != A && i != B) inner[ni++] = i;
        {
            FactorExt fx[2];
            int nf = 0, escalar = 0;
            Estados EA, EB;
            int abA[MAXL], abB[MAXL], nab = 0, e;
            double total = 0.0;
            size_t *offA[3], *offB[3];
            int f;
            memset(fx, 0, sizeof(fx));
            if (ni == 1) {
                PataF pf[3];
                fx[0].r = patas_factor(c, inner[0], A, B, -1, 0, pf, fx[0].qv, fx[0].ql);
                fx[0].F = factor(c, inner[0], fx[0].r, pf);
                nf = 1;
            } else if (ni == 2) {
                int C = inner[0], D = inner[1];
                int ecd = aristas_entre(c, C, D);
                if (ecd == 0) {
                    PataF pf[3];
                    fx[0].r = patas_factor(c, C, A, B, -1, 0, pf, fx[0].qv, fx[0].ql);
                    fx[0].F = factor(c, C, fx[0].r, pf);
                    fx[1].r = patas_factor(c, D, A, B, -1, 0, pf, fx[1].qv, fx[1].ql);
                    fx[1].F = factor(c, D, fx[1].r, pf);
                    nf = 2;
                } else if (ecd == 1) {
                    PataF pf[3];
                    fx[0].r = patas_factor(c, C, A, B, D, 1, pf, fx[0].qv, fx[0].ql);
                    fx[0].F = factor(c, C, fx[0].r, pf);
                    fx[1].r = patas_factor(c, D, A, B, C, 0, pf, fx[1].qv, fx[1].ql);
                    fx[1].F = factor(c, D, fx[1].r, pf);
                    fx[0].esc = fx[1].esc = 1;
                    nf = 2; escalar = 1;
                } else {
                    int l;
                    fx[0].F = factor_conjunto(c, C, D);
                    fx[0].r = 2;
                    for (l = 0; l < c->nleg[C]; l++)
                        if (c->kind[C][l] == K_ARI && c->otro_v[C][l] != D) {
                            fx[0].qv[0] = (c->otro_v[C][l] == A) ? 0 : 1; fx[0].ql[0] = c->otro_l[C][l];
                        }
                    for (l = 0; l < c->nleg[D]; l++)
                        if (c->kind[D][l] == K_ARI && c->otro_v[D][l] != C) {
                            fx[0].qv[1] = (c->otro_v[D][l] == A) ? 0 : 1; fx[0].ql[1] = c->otro_l[D][l];
                        }
                    nf = 1;
                }
            }
            estados(c, A, usar_orb, &EA);
            estados(c, B, 0, &EB);
            /* edges A-B */
            for (e = 0; e < c->nleg[A]; e++) if (c->kind[A][e] == K_ARI && c->otro_v[A][e] == B) { abA[nab] = e; abB[nab] = c->otro_l[A][e]; nab++; }
            /* partial offsets of each factor (without the scalar axis) */
            for (f = 0; f < nf; f++) {
                int rr = fx[f].esc ? fx[f].r - 1 : fx[f].r, j;
                int s;
                offA[f] = reserva(sizeof(size_t) * (EA.n > 0 ? EA.n : 1));
                offB[f] = reserva(sizeof(size_t) * (EB.n > 0 ? EB.n : 1));
                for (s = 0; s < EA.n; s++) {
                    size_t o = 0;
                    for (j = 0; j < rr; j++) if (fx[f].qv[j] == 0) o += (size_t)EA.ln[(size_t)s * EA.nl + fx[f].ql[j]] * potencia(fx[f].r - j - 1);
                    offA[f][s] = o;
                }
                for (s = 0; s < EB.n; s++) {
                    size_t o = 0;
                    for (j = 0; j < rr; j++) if (fx[f].qv[j] == 1) o += (size_t)EB.ln[(size_t)s * EB.nl + fx[f].ql[j]] * potencia(fx[f].r - j - 1);
                    offB[f][s] = o;
                }
            }
            {
                int sa;
                int nth = 1;
#ifdef _OPENMP
                nth = omp_get_max_threads();
#endif
                {
                    double *parc = reserva(sizeof(double) * nth);
                    double *comp = reserva(sizeof(double) * nth);
#pragma omp parallel for schedule(dynamic, 4)
                    for (sa = 0; sa < EA.n; sa++) {
                        int ib, t = 0, q;
                        double wa = EA.w[sa], acc = 0.0, cacc = 0.0;
                        const int *la = EA.ln + (size_t)sa * EA.nl;
                        const double *ra[MAXL];
#ifdef _OPENMP
                        t = omp_get_thread_num();
#endif
                        if (wa == 0.0) continue;
                        for (q = 0; q < nab; q++) ra[q] = c->mat[A][abA[q]] + (size_t)la[abA[q]] * K;
                        for (ib = 0; ib < EB.n; ib++) {
                            const int *lb = EB.ln + (size_t)ib * EB.nl;
                            double v = EB.w[ib], y, tt;
                            if (v == 0.0) continue;
                            for (q = 0; q < nab; q++) v *= ra[q][lb[abB[q]]];
                            if (escalar) {
                                const double *u0 = fx[0].F + (offA[0][sa] + offB[0][ib]);
                                const double *u1 = fx[1].F + (offA[1][sa] + offB[1][ib]);
                                double d = 0.0;
                                int kk;
                                for (kk = 0; kk < K; kk++) d += u0[kk] * u1[kk];
                                v *= d;
                            } else {
                                for (q = 0; q < nf; q++) v *= fx[q].F[offA[q][sa] + offB[q][ib]];
                            }
                            y = v - cacc; tt = acc + y; cacc = (tt - acc) - y; acc = tt;
                        }
                        acc *= wa;
                        {
                            double y = acc - comp[t], tt = parc[t] + y;
                            comp[t] = (tt - parc[t]) - y; parc[t] = tt;
                        }
                    }
                    for (sa = 0; sa < nth; sa++) total += parc[sa];
                    free(parc); free(comp);
                }
            }
            for (f = 0; f < nf; f++) { free(offA[f]); free(offB[f]); free(fx[f].F); }
            libera(&EA); libera(&EB);
            return total;
        }
    }
}

/* ------------------------------------------------------------------ reading of the classes and output */
static int lee_clases(const char *ruta, ClaseTxt **out) {
    FILE *f = fopen(ruta, "r");
    int n, i;
    ClaseTxt *c;
    if (!f) error("the list of classes cannot be opened");
    if (fscanf(f, "%d", &n) != 1) error("classes");
    c = reserva(sizeof(ClaseTxt) * n);
    for (i = 0; i < n; i++) {
        int v, e;
        if (fscanf(f, "%31s %d %d %d %lld %lld", c[i].patron, &c[i].idx, &c[i].nv, &c[i].ne, &c[i].pnum, &c[i].pden) != 6) error("class");
        for (v = 0; v < c[i].nv; v++) {
            if (fscanf(f, "%7s", c[i].vtxt[v]) != 1) error("vertex");
            c[i].vt[v] = (c[i].vtxt[v][0] == 'k') ? 0 : (c[i].vtxt[v][0] == 'c') ? 1 : 2;
            c[i].vg[v] = atoi(c[i].vtxt[v] + 1);
        }
        for (e = 0; e < c[i].ne; e++) if (fscanf(f, "%d %d", &c[i].eu[e], &c[i].ew[e]) != 2) error("edge");
    }
    fclose(f);
    *out = c;
    return n;
}

int main(int argc, char **argv) {
    ClaseTxt *ct;
    int nc, i, orb = 1, nth = 1;
    double V2 = 0, X1 = 0, V3 = 0, X2 = 0, t0, t1;
    double *val, *seg;
    FILE *fo;
    if (argc < 4) { fprintf(stderr, "usage: three_loops BOARD.bin classes.txt OUTPUT.json [orbits]\n"); return 1; }
    if (argc >= 5) orb = atoi(argv[4]);
    if (argc >= 6) WREG = atof(argv[5]);
    if (WREG <= 0.0) error("w must be positive");
    carga(argv[1]);
    nc = lee_clases(argv[2], &ct);
    val = reserva(sizeof(double) * nc);
    seg = reserva(sizeof(double) * nc);
#ifdef _OPENMP
    nth = omp_get_max_threads();
#endif
    t0 = reloj();
    for (i = 0; i < nc; i++) {
        Clase c;
        double ta = reloj(), w;
        int salta = 0;
        if (strncmp(ct[i].patron, "un_punto", 8) == 0 && !NULO) salta = 1;
        if (!salta) {
            arma(&ct[i], &c);
            val[i] = evalua(&c, orb);
        } else val[i] = 0.0;
        seg[i] = reloj() - ta;
        w = (double)ct[i].pnum / (double)ct[i].pden;
        if (!strcmp(ct[i].patron, "vacio_L2")) V2 += w * val[i];
        else if (!strcmp(ct[i].patron, "un_punto_L1")) X1 += w * val[i];
        else if (!strcmp(ct[i].patron, "vacio_L3")) V3 += w * val[i];
        else if (!strcmp(ct[i].patron, "un_punto_L2")) X2 += w * val[i];
    }
    t1 = reloj();
    fo = fopen(argv[3], "w");
    if (!fo) error("the output cannot be opened");
    fprintf(fo, "{\n \"program\": \"three_loops.c\",\n \"n\": %d, \"N\": %d, \"L\": %d, \"K\": %d, \"threads\": %d, \"orbits\": %d, \"norb\": %d, \"w\": %.17g,\n",
            NB, N, L, K, nth, orb, orb ? norb : N, WREG);
    fprintf(fo, " \"V2\": %.17g, \"X1\": %.17g, \"V3\": %.17g, \"X2\": %.17g,\n", V2, X1, V3, X2);
    fprintf(fo, " \"T2\": %.17g, \"T3\": %.17g, \"seconds\": %.3f,\n", NB * (V2 + X1), (double)NB * NB * (V3 + X2 - 0.5 * X1 * X1), t1 - t0);
    fprintf(fo, " \"classes\": [\n");
    for (i = 0; i < nc; i++) {
        int v, e;
        fprintf(fo, "  {\"pattern\": \"%s\", \"i\": %d, \"vertices\": [", ct[i].patron, ct[i].idx);
        for (v = 0; v < ct[i].nv; v++) fprintf(fo, "%s\"%s\"", v ? ", " : "", ct[i].vtxt[v]);
        fprintf(fo, "], \"edges\": [");
        for (e = 0; e < ct[i].ne; e++) fprintf(fo, "%s[%d, %d]", e ? ", " : "", ct[i].eu[e], ct[i].ew[e]);
        fprintf(fo, "], \"weight\": \"%lld/%lld\", \"value\": %.17g, \"seconds\": %.3f}%s\n", ct[i].pnum, ct[i].pden, val[i], seg[i],
                i + 1 < nc ? "," : "");
    }
    fprintf(fo, " ]\n}\n");
    fclose(fo);
    printf("n = %d  K = %d  T2 = %.12f  T3 = %.12f  (%.2f s, %d threads)\n", NB, K, NB * (V2 + X1),
           (double)NB * NB * (V3 + X2 - 0.5 * X1 * X1), t1 - t0, nth);
    return 0;
}
