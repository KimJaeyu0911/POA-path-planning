#include <limits.h>
#include "base.c"
/* A* 진행 중 OPEN 리스트 스냅샷의 f 분포 통계 (Base map과 Risk map, double 비용) */
static double fv[4*MAXN]; int nf;
int cmpd(const void *a, const void *b) { double x = *(double*)a, y = *(double*)b; return (x > y) - (x < y); }
int scales[4] = { 1, 10, 100, 1000 };
typedef struct { double snaps, open, fmin, fmax, range, rangeMax, distinct, gapMin, gapMean, gapMinAll; double coll[4], collEnt[4]; } Acc;
void snapshot(Acc *A) {
    nf = 0;
    for (int k = 0; k < heapSize; k++) { Item *it = &heap[k];
        if (!isClosed[it->r][it->c] && fabs(it->g - G[it->r][it->c]) < EPS) fv[nf++] = it->f; }
    if (nf < 2) return;
    qsort(fv, nf, sizeof(double), cmpd);
    // 서로 다른 f 값과 간격
    static double dv[4*MAXN]; static int dc[4*MAXN]; int nd = 0;
    for (int i = 0; i < nf; i++) { if (nd && fv[i] - dv[nd-1] < 1e-9) dc[nd-1]++; else { dv[nd] = fv[i]; dc[nd] = 1; nd++; } }
    double gmin = 1e18, gsum = 0; for (int i = 1; i < nd; i++) { double g = dv[i] - dv[i-1]; if (g < gmin) gmin = g; gsum += g; }
    A->snaps++; A->open += nf; A->fmin += fv[0]; A->fmax += fv[nf-1]; A->range += fv[nf-1] - fv[0];
    if (fv[nf-1] - fv[0] > A->rangeMax) A->rangeMax = fv[nf-1] - fv[0];
    A->distinct += nd;
    if (nd > 1) { A->gapMin += gmin; A->gapMean += gsum / (nd - 1); if (gmin < A->gapMinAll) A->gapMinAll = gmin; }
    // 배율별 : 서로 다른 실수 f인데 같은 정수 키가 된 비율
    for (int s = 0; s < 4; s++) {
        int collV = 0, collE = 0;
        for (int i = 0; i < nd; ) { long long key = llround(dv[i] * scales[s]); int j = i, ent = 0;
            while (j < nd && llround(dv[j] * scales[s]) == key) { ent += dc[j]; j++; }
            if (j - i > 1) { collV += j - i; collE += ent; }
            i = j; }
        A->coll[s] += (double)collV / nd; A->collEnt[s] += (double)collE / nf;
    }
}
int main(void) {
    srand((unsigned)time(NULL));
    Config cf[2] = { { "Base", 0, 0, 1 }, { "Risk", 3, 2, 1 } };
    int sizes[3] = { 32, 64, 128 };
    for (int ci = 0; ci < 2; ci++) for (int s = 0; s < 3; s++) {
        Acc A = { 0 }; A.gapMinAll = 1e18;
        for (int m = 0; m < 100; m++) {
            int a, b, c, d; generateMap(sizes[s], sizes[s], 0.15); computeObstacleDistance();
            if (!pickStartGoal(&a, &b, &c, &d)) continue;
            prepareCost(&cf[ci]);
            /* astar()를 그대로 쓰되 pop 20회마다 스냅샷 : 여기서는 동일 로직을 인라인 */
            for (int i = 0; i < ROWS; i++) for (int j = 0; j < COLS; j++) { G[i][j] = INF; isOpen[i][j] = isClosed[i][j] = 0; }
            heapSize = 0; G[a][b] = 0; heapPush(a, b, H(a, b, c, d), 0); isOpen[a][b] = 1; int pops = 0;
            while (heapSize) {
                if (pops % 20 == 0) snapshot(&A);
                Item cur = heapPop(); int r = cur.r, cc = cur.c;
                if (isClosed[r][cc] || cur.g > G[r][cc] + EPS) continue;
                pops++;
                if (r == c && cc == d) break;
                isClosed[r][cc] = 1;
                for (int k = 0; k < 4; k++) { int nr = r + dr[k], nc = cc + dc[k];
                    if (nr < 0 || nr >= ROWS || nc < 0 || nc >= COLS || !passable[nr][nc] || isClosed[nr][nc]) continue;
                    double ng = G[r][cc] + cellCost[nr][nc]; if (ng >= G[nr][nc] - EPS) continue;
                    G[nr][nc] = ng; heapPush(nr, nc, ng + H(nr, nc, c, d), ng); }
            }
        }
        double n = A.snaps;
        printf("%s %d snaps=%.0f open=%.1f fmin=%.2f fmax=%.2f range=%.3f rangeMax=%.3f distinct=%.1f gapMin=%.4f gapMinAll=%.4f gapMean=%.4f",
            cf[ci].name, sizes[s], n, A.open/n, A.fmin/n, A.fmax/n, A.range/n, A.rangeMax, A.distinct/n, A.gapMin/n, A.gapMinAll, A.gapMean/n);
        for (int k = 0; k < 4; k++) printf(" | x%d val=%.1f%% ent=%.1f%%", scales[k], 100*A.coll[k]/n, 100*A.collEnt[k]/n);
        printf("\n");
    }
}
