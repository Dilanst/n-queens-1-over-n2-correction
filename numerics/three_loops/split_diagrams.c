/* The terms by which three_loops.c differs from the sum of cost two: A, A1, Xc, B and B1. C with OpenMP.

   Usage:  split_diagrams BOARD.bin DIRECTORY OUTPUT.json
           DIRECTORY contains split_classes.txt, split_geometries.txt and split_tasks.txt.

   The lists describe diagrams whose identities have already been solved. A geometry is a set of positions with the lines
   that they share. A class is a geometry with the ends of its field edges. A task joins classes by the field d.
   Step 1: for each geometry, runs over its realizations on the board (coincident positions included) and adds the
           entries of the dense classes (at most three ends) to their tensors, indexed by the lines at the ends, with
           weight prod P_z^m (times the mark, if there is one). Each tensor is made symmetric in the ends of each type.
   Step 2: tensors of the classes with some ends multiplied by d, then the graph of shared nodes (each node sums one line
           of the product of its inputs; repeated labels are diagonals) and finally the tasks. A task is a product of
           scalars or leaves a tensor on the ends of one class of step 3. Tensors of the same form are added.
   Step 3: runs again over the geometries for the classes with more ends and adds, for each realization, that tensor times
           the field edges between its own ends.
*/
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifdef _MSC_VER
#define inline __inline
#endif

static double reloj(void) {
#ifdef _OPENMP
    return omp_get_wtime();
#else
    return 0.0;
#endif
}
static void error(const char *m) { fprintf(stderr, "error: %s\n", m); exit(1); }
static void *reserva(size_t n) { void *p = calloc(n ? n : 1, 1); if (!p) error("memory"); return p; }

/* ------------------------------------------------------------------ system */
static int N, L, K, NB, NULO;
static double WREG = 1.0, FX;
static double *P, *Gp, *Dm, *dDiag;
static int *lin;
static int *csr_ini[4], *csr_cas[4];
static int *cruce[4][4];          /* cruce[X][Y][lX*K + lY] = cell or -1 */
static int loff[4], lnum[4];      /* lines of each family: [loff, loff + lnum) */

static void lee(void *p, size_t t, size_t n, FILE *f) { if (fread(p, t, n, f) != n) error("reading"); }

static void carga_sistema(const char *ruta) {
    FILE *f = fopen(ruta, "rb");
    char mag[4];
    int cab[6], i, j, X, Y, norb;
    double *fv;
    if (!f) error("board file");
    lee(mag, 1, 4, f);
    if (memcmp(mag, "MT3", 3)) error("format");
    lee(cab, 4, 6, f);
    N = cab[1]; L = cab[2]; K = cab[3]; NB = cab[4]; NULO = cab[5];
    P = reserva(8 * (size_t)N); lin = reserva(4 * (size_t)N * L); Gp = reserva(8 * (size_t)K * K); fv = reserva(8 * (size_t)K);
    lee(P, 8, N, f); lee(lin, 4, (size_t)N * L, f); lee(Gp, 8, (size_t)K * K, f); lee(fv, 8, K, f);
    lee(&norb, 4, 1, f);
    fclose(f);
    if (NULO && WREG != 1.0) {
        double *em = reserva(8 * (size_t)K), a = 1.0 / WREG - 1.0;
        for (i = 0; i < NB; i++) { em[i] = 1.0 / sqrt(2.0 * NB); em[NB + i] = -1.0 / sqrt(2.0 * NB); }
        for (i = 0; i < K; i++) for (j = 0; j < K; j++) Gp[(size_t)i * K + j] += a * em[i] * em[j];
        free(em);
    }
    FX = 1.0 / (2.0 * NB);
    Dm = reserva(8 * (size_t)K * K); dDiag = reserva(8 * (size_t)K);
    for (i = 0; i < K * K; i++) Dm[i] = -Gp[i];
    for (i = 0; i < K; i++) { Dm[(size_t)i * K + i] += 1.0; dDiag[i] = Dm[(size_t)i * K + i]; }
    free(fv);
    for (X = 0; X < L; X++) {
        int mn = K, mx = -1, z, *cnt = reserva(4 * (size_t)(K + 1)), *pos;
        for (z = 0; z < N; z++) { int l = lin[(size_t)z * L + X]; if (l < mn) mn = l; if (l > mx) mx = l; cnt[l + 1]++; }
        loff[X] = mn; lnum[X] = mx - mn + 1;
        for (i = 0; i < K; i++) cnt[i + 1] += cnt[i];
        csr_ini[X] = reserva(4 * (size_t)(K + 1)); memcpy(csr_ini[X], cnt, 4 * (size_t)(K + 1));
        csr_cas[X] = reserva(4 * (size_t)N); pos = reserva(4 * (size_t)K); memcpy(pos, cnt, 4 * (size_t)K);
        for (z = 0; z < N; z++) { int l = lin[(size_t)z * L + X]; csr_cas[X][pos[l]++] = z; }
        free(pos); free(cnt);
    }
    for (X = 0; X < L; X++)
        for (Y = 0; Y < L; Y++) {
            int z;
            if (X == Y) continue;
            cruce[X][Y] = reserva(4 * (size_t)K * K);
            for (i = 0; i < K * K; i++) cruce[X][Y][i] = -1;
            for (z = 0; z < N; z++) cruce[X][Y][(size_t)lin[(size_t)z * L + X] * K + lin[(size_t)z * L + Y]] = z;
        }
}

static size_t potK(int r) { size_t s = 1; int i; for (i = 0; i < r; i++) s *= (size_t)K; return s; }

/* ------------------------------------------------------------------ classes */
typedef struct { int x, i, r, nc, nk, k, eps, densa, libre; double *T; } ClaseP;
static ClaseP *cls;
static int ncls;

static void carga_clases(const char *dir) {
    char ruta[1024], buf[32];
    FILE *f;
    int i;
    snprintf(ruta, sizeof ruta, "%s/split_classes.txt", dir);
    f = fopen(ruta, "r");
    if (!f || fscanf(f, "%31s %d", buf, &ncls) != 2) error("classes");
    cls = reserva(sizeof(ClaseP) * ncls);
    for (i = 0; i < ncls; i++) {
        ClaseP *c = &cls[i];
        int id;
        if (fscanf(f, "%31s %d %d %d %d %d %d %d %d %d", buf, &id, &c->x, &c->i, &c->r, &c->nc, &c->nk, &c->eps, &c->densa,
                   &c->libre) != 10 || id != i) error("class");
        c->k = c->nc + c->nk;
        if (c->densa && !c->libre) c->T = reserva(8 * potK(c->k));
    }
    fclose(f);
    /* free knots: diagonal tensor (all its ends on the same line); the weight of the knot is in the task */
}

/* ------------------------------------------------------------------ geometries and entries */
typedef struct { int cls, tx, nm, k, mult_id; double w; int t[8], X[8], a[8]; } Entrada;
typedef struct {
    int qd, xc, ngr;
    int grX[16], grn[16], grp[16][8];
    int ne; Entrada *e;
    int nmult; int mult[16][8];
} Geom;
static Geom *geos;
static int ngeos;

static void carga_geometrias(const char *dir) {
    char ruta[1024], buf[32];
    FILE *f;
    int g, cap = 0;
    snprintf(ruta, sizeof ruta, "%s/split_geometries.txt", dir);
    f = fopen(ruta, "r");
    if (!f || fscanf(f, "%31s %d", buf, &ngeos) != 2) error("geometries");
    geos = reserva(sizeof(Geom) * ngeos);
    g = -1;
    while (fscanf(f, "%31s", buf) == 1) {
        if (!strcmp(buf, "g")) {
            Geom *G;
            int id, j, m;
            if (fscanf(f, "%d", &id) != 1) error("g");
            g = id; G = &geos[g];
            if (fscanf(f, "%d %d %d", &G->qd, &G->xc, &G->ngr) != 3) error("g2");
            if (G->qd > 8 || G->ngr > 16) error("geometry too large");
            for (j = 0; j < G->ngr; j++) {
                if (fscanf(f, "%d %d", &G->grX[j], &G->grn[j]) != 2) error("group");
                for (m = 0; m < G->grn[j]; m++) if (fscanf(f, "%d", &G->grp[j][m]) != 1) error("group2");
            }
            cap = 0;
        } else if (!strcmp(buf, "e")) {
            Geom *G = &geos[g];
            Entrada *E;
            int j, mm[8], found = -1;
            if (G->ne == cap) { cap = cap ? 2 * cap : 8; G->e = realloc(G->e, sizeof(Entrada) * cap); if (!G->e) error("mem"); }
            E = &G->e[G->ne++];
            memset(E, 0, sizeof(*E));
            if (fscanf(f, "%d %lf %d %d", &E->cls, &E->w, &E->tx, &E->nm) != 4) error("e");
            for (j = 0; j < E->nm; j++) if (fscanf(f, "%d", &mm[j]) != 1) error("e2");
            if (fscanf(f, "%d", &E->k) != 1 || E->k > 8) error("e3");
            for (j = 0; j < E->k; j++) if (fscanf(f, "%d %d %d", &E->t[j], &E->X[j], &E->a[j]) != 3) error("e4");
            for (j = 0; j < G->nmult; j++) if (!memcmp(G->mult[j], mm, sizeof(int) * G->qd)) found = j;
            if (found < 0) { if (G->nmult == 16) error("too many multiplicities"); memcpy(G->mult[G->nmult], mm, sizeof(int) * G->qd); found = G->nmult++; }
            E->mult_id = found;
        } else error("geometries: label");
    }
    fclose(f);
}

/* ------------------------------------------------------------------ realizations */
typedef void (*Visita)(const Geom *G, const int *z, const double *pw, int linea_libre, void *ctx, int hilo);

typedef struct { int orden[8]; int nr[8]; int rX[8][8], rp[8][8]; } OrdenGeo;

static void prepara_orden(const Geom *G, OrdenGeo *o) {
    int puesto[8] = {0}, n = 0, p, j, m, mm;
    memset(o, 0, sizeof(*o));
    if (G->qd == 0) return;
    o->orden[n++] = 0; puesto[0] = 1;
    while (n < G->qd) {
        int mejor = -1, mc = -1;
        for (p = 0; p < G->qd; p++) {
            int c = 0;
            if (puesto[p]) continue;
            for (j = 0; j < G->ngr; j++) {
                int dentro = 0, alguno = 0;
                for (m = 0; m < G->grn[j]; m++) { if (G->grp[j][m] == p) dentro = 1; else if (puesto[G->grp[j][m]]) alguno = 1; }
                if (dentro && alguno) c++;
            }
            if (c > mc) { mc = c; mejor = p; }
        }
        o->orden[n++] = mejor; puesto[mejor] = 1;
    }
    /* relations of each position (in its turn) with one already placed, by family */
    for (n = 1; n < G->qd; n++) {
        int pp = o->orden[n];
        o->nr[n] = 0;
        for (j = 0; j < G->ngr; j++) {
            int dentro = 0, rep = -1;
            for (m = 0; m < G->grn[j]; m++) if (G->grp[j][m] == pp) dentro = 1;
            if (!dentro) continue;
            for (mm = 0; mm < n; mm++) {
                for (m = 0; m < G->grn[j]; m++) if (G->grp[j][m] == o->orden[mm]) { rep = o->orden[mm]; break; }
                if (rep >= 0) break;
            }
            if (rep >= 0) { o->rX[n][o->nr[n]] = G->grX[j]; o->rp[n][o->nr[n]] = rep; o->nr[n]++; }
        }
        if (o->nr[n] == 0) error("geometry not connected");
    }
}

static void recorre_rec(const Geom *G, const OrdenGeo *o, int n, int *z, Visita vis, void *ctx, int hilo) {
    int pp, i, m;
    if (n == G->qd) {
        double pw[16];
        for (m = 0; m < G->nmult; m++) {
            double s = 1.0;
            for (i = 0; i < G->qd; i++) { int e; for (e = 0; e < G->mult[m][i]; e++) s *= P[z[i]]; }
            pw[m] = s;
        }
        vis(G, z, pw, -1, ctx, hilo);
        return;
    }
    pp = o->orden[n];
    if (o->nr[n] == 1) {
        int X = o->rX[n][0], l = lin[(size_t)z[o->rp[n][0]] * L + X], q;
        for (q = csr_ini[X][l]; q < csr_ini[X][l + 1]; q++) { z[pp] = csr_cas[X][q]; recorre_rec(G, o, n + 1, z, vis, ctx, hilo); }
    } else {
        int X = o->rX[n][0], Y = o->rX[n][1], c, ok = 1;
        int lx = lin[(size_t)z[o->rp[n][0]] * L + X], ly = lin[(size_t)z[o->rp[n][1]] * L + Y];
        if (X == Y) error("two relations of the same family");
        c = cruce[X][Y][(size_t)lx * K + ly];
        if (c < 0) return;
        for (i = 2; i < o->nr[n]; i++) {
            int Z = o->rX[n][i];
            if (lin[(size_t)c * L + Z] != lin[(size_t)z[o->rp[n][i]] * L + Z]) { ok = 0; break; }
        }
        /* the other relations of the same family need no check: the representative is the first one placed */
        if (!ok) return;
        z[pp] = c;
        recorre_rec(G, o, n + 1, z, vis, ctx, hilo);
    }
}

/* runs over all the realizations of G, in parallel over the cell of the first position */
static void recorre(const Geom *G, Visita vis, void *ctx) {
    OrdenGeo o;
    prepara_orden(G, &o);
    if (G->qd == 0) {
        /* mark alone: the lines of its family, weight f */
        int l;
        double pw[16];
        int m;
        for (m = 0; m < 16; m++) pw[m] = 1.0;
        for (l = loff[G->xc]; l < loff[G->xc] + lnum[G->xc]; l++) vis(G, NULL, pw, l, ctx, 0);
        return;
    }
    {
        int z0;
#pragma omp parallel for schedule(dynamic, 1)
        for (z0 = 0; z0 < N; z0++) {
            int z[8], hilo = 0;
#ifdef _OPENMP
            hilo = omp_get_thread_num();
#endif
            z[o.orden[0]] = z0;
            recorre_rec(G, &o, 1, z, vis, ctx, hilo);
        }
    }
}

static inline int linea_ext(const Entrada *E, int j, const int *z, int libre) {
    if (E->a[j] < 0) return libre;
    return lin[(size_t)z[E->a[j]] * L + E->X[j]];
}

/* step 1: sums in the dense tensors */
static void visita_densa(const Geom *G, const int *z, const double *pw, int libre, void *ctx, int hilo) {
    int i, j;
    (void)ctx; (void)hilo;
    for (i = 0; i < G->ne; i++) {
        const Entrada *E = &G->e[i];
        const ClaseP *c = &cls[E->cls];
        double v;
        size_t off = 0;
        if (!c->densa || c->libre) continue;
        v = E->w * pw[E->mult_id];
        if (E->tx) v *= FX;
        if (G->qd == 0) v = E->w * FX;
        for (j = 0; j < E->k; j++) off = off * K + (size_t)linea_ext(E, j, z, libre);
#pragma omp atomic
        c->T[off] += v;
    }
}

static int permutaciones(int n, int out[6][3]) {
    static const int p1[1][3] = {{0, 0, 0}};
    static const int p2[2][3] = {{0, 1, 0}, {1, 0, 0}};
    static const int p3[6][3] = {{0, 1, 2}, {0, 2, 1}, {1, 0, 2}, {1, 2, 0}, {2, 0, 1}, {2, 1, 0}};
    int m = (n <= 1) ? 1 : (n == 2 ? 2 : 6), a;
    for (a = 0; a < m; a++) memcpy(out[a], n <= 1 ? p1[0] : (n == 2 ? p2[a] : p3[a]), sizeof(int) * 3);
    return m;
}

static void simetriza(ClaseP *c) {
    /* mean over the permutations of the ends of type c and of the ends of type k */
    int k = c->k, nc = c->nc, nk = c->k - c->nc, i, j, a, b, np = 0, npc, npk;
    int pc[6][3], pk[6][3], perms[36][3];
    size_t tot = potK(k), s;
    double *R;
    if (k < 2) return;
    npc = permutaciones(nc, pc);
    npk = permutaciones(nk, pk);
    for (a = 0; a < npc; a++)
        for (b = 0; b < npk; b++) {
            for (i = 0; i < nc; i++) perms[np][i] = pc[a][i];
            for (i = 0; i < nk; i++) perms[np][nc + i] = nc + pk[b][i];
            np++;
        }
    R = reserva(8 * tot);
    for (s = 0; s < tot; s++) {
        int ix[3];
        size_t r = s;
        for (i = k - 1; i >= 0; i--) { ix[i] = (int)(r % K); r /= K; }
        for (j = 0; j < np; j++) {
            size_t off = 0;
            for (i = 0; i < k; i++) off = off * K + ix[perms[j][i]];
            R[s] += c->T[off];
        }
        R[s] /= np;
    }
    free(c->T);
    c->T = R;
}

/* ------------------------------------------------------------------ tensors of the classes multiplied by the field */
typedef struct { int cls, dc, dk, ar; double *T; } Variante;
static Variante *vrs;
static int nvrs;

/* T multiplied by d on the axis j (d is symmetric): R[a, c', b] = sum_c T[a, c, b] d[c, c'] */
static double *viste(const double *T, int ar, int j) {
    size_t A = potK(j), B = potK(ar - 1 - j), tot = potK(ar);
    double *R = reserva(8 * tot);
    if (B >= 8) {
        int ac;
#pragma omp parallel for schedule(static)
        for (ac = 0; ac < (int)(A * (size_t)K); ac++) {
            size_t a = (size_t)ac / K, cp = (size_t)ac % K, c, b;
            double *r = R + (a * K + cp) * B;
            for (c = 0; c < (size_t)K; c++) {
                double w = Dm[c * K + cp];
                const double *t = T + (a * K + c) * B;
                if (w == 0.0) continue;
                for (b = 0; b < B; b++) r[b] += w * t[b];
            }
        }
    } else {
        int aa;
#pragma omp parallel for schedule(static)
        for (aa = 0; aa < (int)A; aa++) {
            size_t c, cp, b;
            for (b = 0; b < B; b++)
                for (c = 0; c < (size_t)K; c++) {
                    double t = T[((size_t)aa * K + c) * B + b];
                    const double *d = Dm + c * K;
                    double *r = R + (size_t)aa * K * B + b;
                    if (t == 0.0) continue;
                    for (cp = 0; cp < (size_t)K; cp++) r[cp * B] += t * d[cp];
                }
        }
    }
    return R;
}

/* These variants are computed when they are first used and freed after the last use (except those read by the tasks). Each
   one is obtained from the live variant of the same class with most ends already multiplied, or from the class. */
static int *v_ultimo, *v_entarea;

static void asegura_variante(int i) {
    Variante *V = &vrs[i];
    const ClaseP *C = &cls[V->cls];
    int j, mejor = -1, a = 0, b = 0, e;
    double *T;
    const double *src;
    if (V->T) return;
    if (V->dc > C->nc || V->dk > C->k - C->nc) error("variant out of range");
    if (V->dc == 0 && V->dk == 0) { V->T = C->T; return; }
    for (j = 0; j < nvrs; j++) {
        const Variante *W = &vrs[j];
        if (j == i || !W->T || W->cls != V->cls || W->dc > V->dc || W->dk > V->dk) continue;
        if (mejor < 0 || W->dc + W->dk > a + b) { mejor = j; a = W->dc; b = W->dk; }
    }
    src = mejor >= 0 ? vrs[mejor].T : C->T;
    T = NULL;
    for (e = a; e < V->dc; e++) { double *R = viste(src, C->k, e); free(T); T = R; src = T; }
    for (e = b; e < V->dk; e++) { double *R = viste(src, C->k, C->nc + e); free(T); T = R; src = T; }
    V->T = T;
}

static void suelta_variante(int i) {
    Variante *V = &vrs[i];
    if (V->T && V->T != cls[V->cls].T) free(V->T);
    V->T = NULL;
}

/* ------------------------------------------------------------------ shared nodes and tasks */
typedef struct { char kind; int id, ar, lab[3]; } Ref;
typedef struct { int r, nin; Ref in[16]; double *T; int ultimo, en_tarea; } Nodo;
static Nodo *nodos;
static int nnodos;

typedef struct {
    char tipo; char et[8]; double coef; int ancla;
    int ns, se[8];
    int np, pa[8], pb[8];
    int nfin; Ref fin[8];
} Tarea;
static Tarea *tareas;
static int ntareas;

static void lee_ref(FILE *f, Ref *R, int conlab) {
    char b[8];
    int j;
    if (fscanf(f, "%7s %d %d", b, &R->id, &R->ar) != 3 || R->ar > 3) error("ref");
    R->kind = b[0];
    for (j = 0; j < R->ar; j++) if (fscanf(f, "%d", &R->lab[j]) != 1) error("ref2");
    (void)conlab;
}

static void carga_tareas(const char *dir) {
    char ruta[1024], buf[32];
    FILE *f;
    int t, i, j;
    snprintf(ruta, sizeof ruta, "%s/split_tasks.txt", dir);
    f = fopen(ruta, "r");
    if (!f || fscanf(f, "%31s %d", buf, &nvrs) != 2 || strcmp(buf, "VARIANTES")) error("tasks: variants");
    vrs = reserva(sizeof(Variante) * (nvrs + 1));
    for (i = 0; i < nvrs; i++) {
        int id;
        if (fscanf(f, "%31s %d %d %d %d", buf, &id, &vrs[i].cls, &vrs[i].dc, &vrs[i].dk) != 5 || id != i) error("v");
        vrs[i].ar = cls[vrs[i].cls].k;
    }
    if (fscanf(f, "%31s %d", buf, &nnodos) != 2 || strcmp(buf, "NODOS")) error("tasks: nodes");
    nodos = reserva(sizeof(Nodo) * (nnodos + 1));
    for (i = 0; i < nnodos; i++) {
        int id;
        Nodo *N = &nodos[i];
        if (fscanf(f, "%31s %d %d %d", buf, &id, &N->r, &N->nin) != 4 || id != i || N->nin > 16 || N->r > 3) error("n");
        for (j = 0; j < N->nin; j++) lee_ref(f, &N->in[j], 1);
        N->ultimo = -1;
    }
    if (fscanf(f, "%31s %d", buf, &ntareas) != 2 || strcmp(buf, "TAREAS")) error("tasks: tasks");
    tareas = reserva(sizeof(Tarea) * (ntareas + 1));
    for (t = 0; t < ntareas; t++) {
        Tarea *T = &tareas[t];
        if (fscanf(f, " %c %7s %lf", &T->tipo, T->et, &T->coef) != 3) error("task");
        T->ancla = -1;
        if (T->tipo == 'R') {
            if (fscanf(f, "%d %d", &T->ancla, &T->ns) != 2 || T->ns > 8) error("R");
            for (i = 0; i < T->ns; i++) if (fscanf(f, "%d", &T->se[i]) != 1) error("R2");
            if (fscanf(f, "%d", &T->np) != 1 || T->np > 8) error("R3");
            for (i = 0; i < T->np; i++) if (fscanf(f, "%d %d", &T->pa[i], &T->pb[i]) != 2) error("R4");
        }
        if (fscanf(f, "%d", &T->nfin) != 1 || T->nfin > 8) error("nfin");
        for (i = 0; i < T->nfin; i++) lee_ref(f, &T->fin[i], 0);
    }
    fclose(f);
    /* last uses of nodes and variants; those read by the tasks live until the end */
    v_ultimo = reserva(sizeof(int) * (nvrs + 1));
    v_entarea = reserva(sizeof(int) * (nvrs + 1));
    for (i = 0; i < nvrs; i++) v_ultimo[i] = -1;
    for (i = 0; i < nnodos; i++)
        for (j = 0; j < nodos[i].nin; j++) {
            if (nodos[i].in[j].kind == 'N') nodos[nodos[i].in[j].id].ultimo = i;
            if (nodos[i].in[j].kind == 'V') v_ultimo[nodos[i].in[j].id] = i;
        }
    for (t = 0; t < ntareas; t++)
        for (i = 0; i < tareas[t].nfin; i++) {
            if (tareas[t].fin[i].kind == 'N') nodos[tareas[t].fin[i].id].en_tarea = 1;
            if (tareas[t].fin[i].kind == 'V') v_entarea[tareas[t].fin[i].id] = 1;
        }
}

static const double *datos(const Ref *R) {
    switch (R->kind) {
    case 'V': return vrs[R->id].T;
    case 'D': return Dm;
    case 'G': return dDiag;
    case 'N': return nodos[R->id].T;
    }
    error("unknown reference");
    return NULL;
}

static void calcula_nodo(int i) {
    Nodo *N = &nodos[i];
    size_t tot = potK(N->r), so[16][4], sk[16];
    const double *dd[16];
    int j, m, r = N->r;
    double *R = reserva(8 * tot);
    for (j = 0; j < N->nin; j++) if (N->in[j].kind == 'V') asegura_variante(N->in[j].id);
    for (j = 0; j < N->nin; j++) {
        const Ref *E = &N->in[j];
        dd[j] = datos(E);
        for (m = 0; m <= r; m++) so[j][m] = 0;
        for (m = 0; m < E->ar; m++) {
            if (E->lab[m] < 0 || E->lab[m] > r) error("label");
            so[j][E->lab[m]] += potK(E->ar - 1 - m);
        }
        sk[j] = so[j][r];
    }
    if (r == 0) {
        size_t k;
        double acc = 0.0;
        for (k = 0; k < (size_t)K; k++) {
            double pr = 1.0;
            for (j = 0; j < N->nin; j++) pr *= dd[j][k * sk[j]];
            acc += pr;
        }
        R[0] = acc;
    } else {
        int o;
#pragma omp parallel for schedule(static)
        for (o = 0; o < (int)tot; o++) {
            size_t rr = (size_t)o, idx[3], b[16], k;
            int jj, ii;
            double acc = 0.0;
            for (jj = r - 1; jj >= 0; jj--) { idx[jj] = rr % K; rr /= K; }
            for (ii = 0; ii < N->nin; ii++) { b[ii] = 0; for (jj = 0; jj < r; jj++) b[ii] += idx[jj] * so[ii][jj]; }
            for (k = 0; k < (size_t)K; k++) {
                double pr = 1.0;
                for (ii = 0; ii < N->nin; ii++) pr *= dd[ii][b[ii] + k * sk[ii]];
                acc += pr;
            }
            R[o] = acc;
        }
    }
    N->T = R;
    for (j = 0; j < N->nin; j++) {
        const Ref *E = &N->in[j];
        if (E->kind == 'N' && nodos[E->id].ultimo == i && !nodos[E->id].en_tarea) { free(nodos[E->id].T); nodos[E->id].T = NULL; }
        if (E->kind == 'V' && v_ultimo[E->id] == i && !v_entarea[E->id]) suelta_variante(E->id);
    }
}

/* forms of the tasks with a class of step 3 */
/* the groups point to shared tensors (variants and nodes read by the tasks); only a merged form has its own tensor */
typedef struct { int et, cls, ng, gn[4], ge[4][3], np, pa[8], pb[8]; const double *gt[4]; double *propio; double coef; int tarea; double suma; } Forma;
static Forma *formas;
static int nformas, capformas;
static int **formas_de, *nformas_de;    /* indices of the forms of each class */
static int depura_formas;
static char etiquetas[16][8];
static int netiq;

static int etiqueta_id(const char *s) {
    int i;
    for (i = 0; i < netiq; i++) if (!strcmp(etiquetas[i], s)) return i;
    strcpy(etiquetas[netiq], s);
    return netiq++;
}

static void agrega_forma(const Tarea *T, int idx) {
    Forma F;
    int i, j, f;
    memset(&F, 0, sizeof F);
    F.et = etiqueta_id(T->et); F.cls = T->ancla; F.coef = T->coef; F.tarea = idx;
    F.np = T->np;
    for (i = 0; i < T->np; i++) { F.pa[i] = T->pa[i]; F.pb[i] = T->pb[i]; }
    for (i = 0; i < T->nfin; i++) {
        const Ref *E = &T->fin[i];
        const double *d = datos(E);
        if (E->ar == 0) { F.coef *= d[0]; continue; }
        if (F.ng == 4) error("too many groups");
        F.gn[F.ng] = E->ar;
        for (j = 0; j < E->ar; j++) F.ge[F.ng][j] = E->lab[j];
        F.gt[F.ng] = d;
        F.ng++;
    }
    /* groups in canonical order (axes, ends); the first one is variable */
    for (i = 1; i < F.ng; i++)
        for (j = i; j > 0; j--) {
            int a = j - 1, b = j, m, mayor = 0;
            if (F.gn[a] != F.gn[b]) mayor = F.gn[a] > F.gn[b];
            else for (m = 0; m < F.gn[a]; m++) if (F.ge[a][m] != F.ge[b][m]) { mayor = F.ge[a][m] > F.ge[b][m]; break; }
            if (!mayor) break;
            { int tg = F.gn[a], te[3]; const double *tp = F.gt[a];
              memcpy(te, F.ge[a], sizeof te); F.gn[a] = F.gn[b]; memcpy(F.ge[a], F.ge[b], sizeof te); F.gt[a] = F.gt[b];
              F.gn[b] = tg; memcpy(F.ge[b], te, sizeof te); F.gt[b] = tp; }
        }
    /* merging by linearity: same label, class, own field edges and groups; the fixed groups (all but the first one) with the
       same shared tensor; the first one is added with its coefficient */
    if (!getenv("PIEZAS_SIN_FUSION")) {
        for (f = 0; f < nformas; f++) {
            Forma *G = &formas[f];
            int igual = 1;
            if (G->et != F.et || G->cls != F.cls || G->ng != F.ng || G->np != F.np) continue;
            if (memcmp(G->pa, F.pa, sizeof(int) * F.np) || memcmp(G->pb, F.pb, sizeof(int) * F.np)) continue;
            for (i = 0; i < F.ng && igual; i++) {
                if (G->gn[i] != F.gn[i] || memcmp(G->ge[i], F.ge[i], sizeof(int) * F.gn[i])) igual = 0;
                if (i > 0 && G->gt[i] != F.gt[i]) igual = 0;
            }
            if (!igual) continue;
            if (F.ng == 0) { G->coef += F.coef; return; }
            {
                size_t s, tot = potK(F.gn[0]);
                if (!G->propio) {
                    G->propio = reserva(8 * tot);
                    for (s = 0; s < tot; s++) G->propio[s] = G->gt[0][s] * G->coef;
                    G->gt[0] = G->propio;
                    G->coef = 1.0;
                }
                for (s = 0; s < tot; s++) G->propio[s] += F.gt[0][s] * F.coef;
            }
            return;
        }
    }
    if (nformas == capformas) { capformas = capformas ? 2 * capformas : 64; formas = realloc(formas, sizeof(Forma) * capformas); }
    formas[nformas++] = F;
}

/* step 3: classes with more ends */
typedef struct { double *acc; int nacc; } Ctx3;     /* acc[z0 * 16 + et]: by cell of the first position (fixed order) */

static void visita_lista(const Geom *G, const int *z, const double *pw, int libre, void *ctx, int hilo) {
    Ctx3 *cx = ctx;
    int i, f, g, j;
    (void)hilo;
    for (i = 0; i < G->ne; i++) {
        const Entrada *E = &G->e[i];
        const ClaseP *c = &cls[E->cls];
        double base;
        int ll[8];
        if (c->densa) continue;
        base = E->w * pw[E->mult_id];
        if (E->tx) base *= FX;
        if (G->qd == 0) base = E->w * FX;
        for (j = 0; j < E->k; j++) ll[j] = linea_ext(E, j, z, libre);
        for (f = 0; f < nformas_de[E->cls]; f++) {
            Forma *F = &formas[formas_de[E->cls][f]];
            double v;
            v = base * F->coef;
            for (g = 0; g < F->ng && v != 0.0; g++) {
                size_t off = 0;
                for (j = 0; j < F->gn[g]; j++) off = off * K + ll[F->ge[g][j]];
                v *= F->gt[g][off];
            }
            for (j = 0; j < F->np && v != 0.0; j++) v *= Dm[(size_t)ll[F->pa[j]] * K + ll[F->pb[j]]];
            cx->acc[(size_t)(G->qd == 0 ? 0 : z[0]) * 16 + F->et] += v;
            if (depura_formas) {
#pragma omp atomic
                F->suma += v;
            }
        }
    }
}

int main(int argc, char **argv) {
    double t0 = reloj(), tot[16] = {0}, totD[16] = {0};
    int g, t, i, hilos = 1;
    FILE *fo;
    if (argc < 4) error("usage: split_diagrams BOARD.bin DIRECTORY OUTPUT.json");
    if (argc > 4) WREG = atof(argv[4]);
    carga_sistema(argv[1]);
    carga_clases(argv[2]);
    carga_geometrias(argv[2]);
    carga_tareas(argv[2]);
#ifdef _OPENMP
    hilos = omp_get_max_threads();
#endif
    for (i = 0; i < 5; i++) {
        static const char *orden[5] = {"A", "A1", "Xc", "B", "B1"};
        etiqueta_id(orden[i]);
    }
    /* step 1 */
    for (g = 0; g < ngeos; g++) {
        int hay = 0;
        for (i = 0; i < geos[g].ne; i++) if (cls[geos[g].e[i].cls].densa) hay = 1;
        if (hay) recorre(&geos[g], visita_densa, NULL);
    }
    for (i = 0; i < ncls; i++) if (cls[i].densa && !cls[i].libre) simetriza(&cls[i]);
    fprintf(stderr, "step 1: %.1f s\n", reloj() - t0);
    /* step 2: nodes (with the variants at their first use) and tasks */
    for (i = 0; i < nvrs; i++)
        if (!cls[vrs[i].cls].densa || cls[vrs[i].cls].libre) error("variant of a class that is not dense");
    for (i = 0; i < nnodos; i++) calcula_nodo(i);
    for (i = 0; i < nvrs; i++) if (v_entarea[i]) asegura_variante(i);
    fprintf(stderr, "nodes: %.1f s\n", reloj() - t0);
    for (t = 0; t < ntareas; t++) {
        const Tarea *T = &tareas[t];
        if (T->tipo == 'D') {
            double v = T->coef;
            for (i = 0; i < T->nfin; i++) v *= datos(&T->fin[i])[0];
            tot[etiqueta_id(T->et)] += v;
            totD[etiqueta_id(T->et)] += v;
            if (getenv("PIEZAS_TAREAS")) fprintf(stderr, "tarea %d %s %.17g\n", t, T->et, v);
        } else agrega_forma(T, t);
    }
    fprintf(stderr, "step 2: %.1f s (%d forms)\n", reloj() - t0, nformas);
    depura_formas = getenv("PIEZAS_SIN_FUSION") != NULL;
    formas_de = reserva(sizeof(int *) * ncls);
    nformas_de = reserva(sizeof(int) * ncls);
    for (i = 0; i < nformas; i++) nformas_de[formas[i].cls]++;
    for (i = 0; i < ncls; i++) { formas_de[i] = reserva(sizeof(int) * (nformas_de[i] + 1)); nformas_de[i] = 0; }
    for (i = 0; i < nformas; i++) formas_de[formas[i].cls][nformas_de[formas[i].cls]++] = i;
    /* step 3 */
    {
        Ctx3 cx;
        cx.acc = reserva(8 * (size_t)N * 16);
        for (g = 0; g < ngeos; g++) {
            int hay = 0;
            for (i = 0; i < geos[g].ne; i++) if (!cls[geos[g].e[i].cls].densa) hay = 1;
            if (hay) {
                double tg = reloj();
                recorre(&geos[g], visita_lista, &cx);
                if (getenv("PIEZAS_PERFIL")) fprintf(stderr, "geo %d qd %d ne %d: %.3f s\n", g, geos[g].qd, geos[g].ne, reloj() - tg);
            }
        }
        for (i = 0; i < N; i++) for (t = 0; t < 16; t++) tot[t] += cx.acc[(size_t)i * 16 + t];
    }
    fprintf(stderr, "step 3: %.1f s\n", reloj() - t0);
    if (getenv("PIEZAS_SIN_FUSION")) for (i = 0; i < nformas; i++) fprintf(stderr, "forma %d %s %.17g\n", formas[i].tarea, etiquetas[formas[i].et], formas[i].suma);
    fo = fopen(argv[3], "w");
    if (!fo) error("output");
    fprintf(fo, "{\"program\": \"split_diagrams.c\", \"n\": %d, \"K\": %d, \"w\": %.17g", NB, K, WREG);
    for (i = 0; i < netiq; i++) fprintf(fo, ", \"%s\": %.17g", etiquetas[i], tot[i]);
    fprintf(fo, ", \"seconds\": %.2f, \"threads\": %d}\n", reloj() - t0, hilos);
    fclose(fo);
    for (i = 0; i < netiq; i++) printf("%s %.15g  (dense classes %.15g)\n", etiquetas[i], tot[i], totD[i]);
    return 0;
}
