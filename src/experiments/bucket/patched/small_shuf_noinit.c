/* 모델 C(고정 배율 버킷 + 내부 실수 비교) vs 모델 D(충돌률에 따라 배율을 높이고 키 재계산) vs 이진 힙
   f값 촘촘함은 지형 위험도에 ±sigma 균등 잡음을 더해 조절 */
#include <limits.h>
#include "../base_noinit.c"

double SIGMA = 0.0, ALPHA = 3.0, BETA = 2.0;
void prepareNoisy(void) {
    for (int i = 0; i < ROWS; i++) for (int j = 0; j < COLS; j++) {
        if (terrain[i][j] == T_WALL) { passable[i][j] = 0; cellCost[i][j] = INF; continue; }
        passable[i][j] = distObs[i][j] > R_ROBOT;
        double u = SIGMA > 0 ? ((rand() / (double)RAND_MAX) * 2 - 1) * SIGMA : 0, R = RISK[terrain[i][j]] + u;
        if (R < 0) R = 0;
        cellCost[i][j] = 1.0 + ALPHA * R + BETA * obstacleCost(distObs[i][j]);
    }
}

#define POOL (4 * MAXN + 16)
#define MAXNB 4000000
int pR[POOL], pC[POOL], pNext[POOL]; double pG[POOL], pF[POOL];
int bHead[MAXNB]; char bMixed[MAXNB]; double bRef[MAXNB];
int closedX[MAXR][MAXC]; double GB[MAXR][MAXC];

typedef struct { int found, expanded, rebuilds; double cost, ms, finalK;
                 long long emptyScans, mixedPops, cmpScanned, inserts, collisions, rekeyed; } Out;

/* adaptive = 0 : 모델 C (K 고정)
   adaptive = 1 : 모델 D (K=1에서 시작, 삽입 1024회마다 충돌률 > 1%이면 K×10 후 OPEN 전체 키 재계산, K 최대 1e5) */
double KCAP = 1e5;
Out runBucket(int sr, int sc, int gr, int gc, double K0, int adaptive) {
    Out o = { 0 }; double t0;
    double wmax = 0;
    for (int i = 0; i < ROWS; i++) for (int j = 0; j < COLS; j++) {
        if (passable[i][j] && cellCost[i][j] > wmax) wmax = cellCost[i][j];
        GB[i][j] = INF; closedX[i][j] = 0; }
    t0 = nowMs();                                  /* 칸 배열 초기화 이후부터 측정 (버킷 배열 준비는 포함) */
    double K = K0; int NB = (int)ceil(K * (wmax + 1.0)) + 2;
    for (int b = 0; b < NB; b++) { bHead[b] = -1; bMixed[b] = 0; }
    int pn = 0, cnt = 0; long long winIns = 0, winCol = 0;
    #define KEY(f) ((long long)floor((f) * K + 1e-9))
    #define LINK(id) do { int b_ = (int)(KEY(pF[id]) % NB); \
        if (bHead[b_] == -1) { bRef[b_] = pF[id]; bMixed[b_] = 0; } \
        else if (bMixed[b_] || fabs(pF[id] - bRef[b_]) > 1e-9) { o.collisions++; winCol++; bMixed[b_] = 1; } \
        pNext[id] = bHead[b_]; bHead[b_] = id; } while (0)
    double h0 = H(sr, sc, gr, gc); long long cur = KEY(h0);
    GB[sr][sc] = 0; pR[pn] = sr; pC[pn] = sc; pG[pn] = 0; pF[pn] = h0; LINK(pn); pn++; cnt++;
    while (cnt) {
        int b = (int)(cur % NB);
        while (bHead[b] == -1) { cur++; b = (int)(cur % NB); o.emptyScans++; }
        int id;
        if (!bMixed[b]) { id = bHead[b]; bHead[b] = pNext[id]; }
        else {                                        // 섞인 버킷 : 실제 최소 f 선택 (정확성 보장)
            o.mixedPops++; int best = bHead[b], bp = -1;
            for (int p = bHead[b], q = -1; p != -1; q = p, p = pNext[p]) { o.cmpScanned++; if (pF[p] < pF[best] - 1e-9) { best = p; bp = q; } }
            id = best; if (bp == -1) bHead[b] = pNext[id]; else pNext[bp] = pNext[id];
        }
        cnt--; if (bHead[b] == -1) bMixed[b] = 0;
        int r = pR[id], c = pC[id]; double g = pG[id];
        if (closedX[r][c] || fabs(g - GB[r][c]) > EPS) continue;
        if (r == gr && c == gc) { o.found = 1; o.cost = g; break; }
        closedX[r][c] = 1; o.expanded++;
        for (int d = 0; d < 4; d++) { int nr = r + dr[d], nc = c + dc[d];
            if (nr < 0 || nr >= ROWS || nc < 0 || nc >= COLS || !passable[nr][nc] || closedX[nr][nc]) continue;
            double ng = g + cellCost[nr][nc]; if (ng >= GB[nr][nc] - EPS) continue;
            GB[nr][nc] = ng;
            pR[pn] = nr; pC[pn] = nc; pG[pn] = ng; pF[pn] = ng + H(nr, nc, gr, gc); LINK(pn); pn++; cnt++;
            o.inserts++; winIns++;
        }
        /* 모델 D : 충돌률 확인 → 배율 상향 + 키 재계산 */
        if (adaptive && winIns >= 1024) {
            if ((double)winCol / winIns > 0.01 && K < KCAP) {
                static int tmp[POOL]; int nt = 0; double fmin = 1e300;
                for (int bb = 0; bb < NB; bb++) for (int p = bHead[bb]; p != -1; p = pNext[p]) {
                    if (closedX[pR[p]][pC[p]] || fabs(pG[p] - GB[pR[p]][pC[p]]) > EPS) continue;   // 오래된 항목은 버림
                    tmp[nt++] = p; if (pF[p] < fmin) fmin = pF[p]; }
                K *= 10; NB = (int)ceil(K * (wmax + 1.0)) + 2;
                for (int bb = 0; bb < NB; bb++) { bHead[bb] = -1; bMixed[bb] = 0; }
                for (int t = 0; t < nt; t++) LINK(tmp[t]);
                cnt = nt; cur = KEY(fmin); o.rebuilds++; o.rekeyed += nt;
            }
            winIns = winCol = 0;
        }
    }
    o.finalK = K; o.ms = nowMs() - t0; return o;
}

int main(int argc, char **argv) {
    int N = argc > 1 ? atoi(argv[1]) : 100;
    int sizes[3] = { 128, 256, 512 };
    struct { const char *cfg; double a, b; } CF[2] = { { "Base", 0, 0 }, { "Full", 3.0, 2.0 } };
    /* 방식 : 0=힙  1..3=모델 C(K=10,100,1000)  4..5=모델 D(K 상한 1e3, 1e5) */
    const char *nm[6] = { "Heap", "B_K10", "B_K100", "B_K1000", "C_cap1e3", "C_cap1e5" };   /* CSV에 쓰는 옛 이름 */
    const char *label[6] = { "Heap", "C_K10", "C_K100", "C_K1000", "D_cap1e3", "D_cap1e5" };   /* 화면에 쓰는 보고서 이름 (모델 C = 고정, 모델 D = 적응) */
    srand((unsigned)time(NULL));
    FILE *fp = fopen("small_shuf_noinit.csv", "w");
    fprintf(fp, "config,size,map,method,found,ms,expanded,cost,heap_cost,same_cost_as_heap,empty_scans,internal_scanned,rebuilds,final_K\n");
    SIGMA = 0;
    for (int ci = 0; ci < 2; ci++) for (int s = 0; s < 3; s++) {
        ALPHA = CF[ci].a; BETA = CF[ci].b; int sz = sizes[s];
        double succ[6] = { 0 }, tS[6] = { 0 }, tAll[6] = { 0 }, ex[6] = { 0 }, em[6] = { 0 }, sc[6] = { 0 }, rb[6] = { 0 }, fk[6] = { 0 }, same[6] = { 0 };
        for (int m = 0; m < N; m++) {
            int a = 0, b = 0, c = 0, d = 0; generateMap(sz, sz, 0.15); computeObstacleDistance();
            int picked = pickStartGoal(&a, &b, &c, &d);
            prepareNoisy();
            Out O[6]; memset(O, 0, sizeof(O));
            if (picked) {
                int ord[6] = { 0, 1, 2, 3, 4, 5 };                       // 실행 순서를 map마다 무작위로 섞어 캐시 순서 효과 제거
                for (int q = 5; q > 0; q--) { int z = rand() % (q + 1), t = ord[q]; ord[q] = ord[z]; ord[z] = t; }
                for (int q = 0; q < 6; q++) switch (ord[q]) {
                    case 0: astar(a, b, c, d, &results[0]);
                            O[0].found = results[0].found; O[0].ms = results[0].timeMs; O[0].expanded = results[0].expanded; O[0].cost = results[0].cost; break;
                    case 1: O[1] = runBucket(a, b, c, d, 10, 0); break;
                    case 2: O[2] = runBucket(a, b, c, d, 100, 0); break;
                    case 3: O[3] = runBucket(a, b, c, d, 1000, 0); break;
                    case 4: KCAP = 1e3; O[4] = runBucket(a, b, c, d, 1, 1); break;
                    case 5: KCAP = 1e5; O[5] = runBucket(a, b, c, d, 1, 1); break;
                }
            }
            for (int k = 0; k < 6; k++) {
                int sm = O[k].found && O[0].found && fabs(O[k].cost - O[0].cost) < 1e-6;
                tAll[k] += O[k].ms; ex[k] += O[k].expanded; em[k] += O[k].emptyScans; sc[k] += O[k].cmpScanned; rb[k] += O[k].rebuilds;
                if (O[k].found) { succ[k]++; tS[k] += O[k].ms; same[k] += sm; if (k >= 4) fk[k] += log10(O[k].finalK); }
                fprintf(fp, "%s,%d,%d,%s,%d,%.5f,%d,%.6f,%.6f,%d,%lld,%lld,%d,%g\n", CF[ci].cfg, sz, m, nm[k], O[k].found, O[k].ms, O[k].expanded,
                        O[k].found ? O[k].cost : -1, O[0].found ? O[0].cost : -1, sm, O[k].emptyScans, O[k].cmpScanned, O[k].rebuilds, k ? O[k].finalK : 0);
            }
        }
        printf("== %s %d (maps=%d)\n", ci ? "Risk" : CF[ci].cfg, sz, N);   /* CSV의 Full = 보고서의 Risk map */
        for (int k = 0; k < 6; k++)
            printf("  %-9s succ=%5.1f%% succ_ms=%8.4f all_ms=%8.4f spd=%5.2f exp=%8.0f empty=%10.0f internal=%9.0f same=%3.0f rebuild=%.2f K=10^%.2f\n",
                   label[k], 100 * succ[k] / N, tS[k] / succ[k], tAll[k] / N, (tS[0] / succ[0]) / (tS[k] / succ[k]), ex[k] / N, em[k] / N, sc[k] / N,
                   same[k], rb[k] / N, k >= 4 ? fk[k] / succ[k] : 0);
        fflush(stdout);
    }
    fclose(fp);
}
