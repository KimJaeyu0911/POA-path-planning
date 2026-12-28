/* =====================================================================================================
   POA 최종 코드 : 경로 위험도(지형 위험도 + 장애물 이격) A*  +  버킷 큐 OPEN 리스트

   경로 위험도 : 칸 비용 w = 1 + ALPHA * R(지형 위험도) + BETA * C_obs(벽까지 거리 d)
                 로봇 반지름(R_ROBOT) 이내의 칸은 통과 불가. w >= 1 이므로 맨해튼 휴리스틱은 남은 비용을 과대평가하지 않는다.
   버킷 큐     : f를 정수 key = floor(f*K)로 바꿔 key별 연결 리스트에 넣는 원형 버킷 큐.
                 한 버킷에 서로 다른 f가 섞이는 비율이 1%를 넘으면 K를 10배로 올리고 key를 다시 계산(K <= K_CAP).
                 섞인 버킷은 실제 최소 f를 골라 꺼낸다. (비용 검증 범위와 결과는 README 참고)

   main 흐름 : generateMap → buildRiskCost [경로 위험도] → pickStartGoal → bucketAstar [버킷 큐] → printResult

   컴파일/실행 : gcc -O2 -o poa_final poa_final.c -lm   →   ./poa_final      (실행할 때마다 다른 랜덤 map)
   map 크기    : 아래 MAP_ROWS, MAP_COLS 를 고친다. (Windows의 rand()는 0~32767이므로 한 변은 32767 이하)
   한글이 깨지면 콘솔을 UTF-8로 바꾼 뒤 실행 (Windows: chcp 65001)
   ===================================================================================================== */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

#define MAP_ROWS   40        /* map 세로 칸 수 */
#define MAP_COLS   40        /* map 가로 칸 수 */
#define WALL_RATIO 0.15      /* 벽 비율 목표 */
#define ALPHA      2.5       /* α : 지형 위험도 가중치 */
#define BETA       2.0       /* β : 장애물 이격 비용 가중치 */
#define R_ROBOT    1         /* 로봇 반지름(칸): 벽까지 거리 d <= R_ROBOT 이면 통과 불가 */
#define D_SAFE     4         /* 벽에서 이 거리(칸) 이상 떨어지면 이격 비용 0 */
#define K_CAP      1000.0    /* 버킷 배율 K의 상한 (K는 1 → 10 → 100 → 1000 으로 커질 수 있음, 10의 거듭제곱으로 둘 것) */

#define N_CELLS (MAP_ROWS * MAP_COLS)
#define IDX(r, c) ((r) * MAP_COLS + (c))
#define INSIDE(r, c) ((r) >= 0 && (r) < MAP_ROWS && (c) >= 0 && (c) < MAP_COLS)
#define INF 1e18
#define EPS 1e-9

/* 지형 코드와 위험도 R : 평지, 들판, 자갈, 갈대, 진흙 */
#define T_FLAT   0           /* 평지 */
#define T_GRASS  1           /* 들판 */
#define T_GRAVEL 2           /* 자갈 */
#define T_REED   3           /* 갈대 */
#define T_MUD    4           /* 진흙 */
#define T_WALL   9           /* 벽 (통과 불가) */
#define T_UNSET  255         /* map 생성 중 아직 지형이 정해지지 않은 칸 */
static const double RISK[5] = { 0.0, 0.2, 0.5, 0.8, 1.0 };
static const char TERRAIN_CHAR[5] = { '.', ',', ':', '"', '~' };
static const int dr[4] = { -1, 1, 0, 0 }, dc[4] = { 0, 0, -1, 1 };

static unsigned char terrain[N_CELLS], passable[N_CELLS], closedF[N_CELLS];   /* 지형 / 이동 가능 / A*에서 확정된 칸 */
static int    distObs[N_CELLS], parentOf[N_CELLS], queue[N_CELLS];            /* 벽까지 거리 / 이전 칸 / BFS 큐 */
static double cellCost[N_CELLS], Gcost[N_CELLS];                              /* 칸 진입 비용 w / start부터의 최소 비용 g */
static int goalR, goalC;

static void *xalloc(size_t n, size_t size) {
    void *p = calloc(n, size);
    if (!p) { fprintf(stderr, "메모리 할당 실패\n"); exit(1); }
    return p;
}

static int rngInt(int n) { return rand() % n; }        /* 0 ~ n-1 */

static double nowMs(void) {
    struct timespec ts;
    timespec_get(&ts, TIME_UTC);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
}

/* =====================================================================================================
   랜덤 지형 map : 씨앗 칸에서 BFS로 번지는 덩어리 지형 + 무작위 직사각형 벽
   ===================================================================================================== */
static void generateMap(double wallRatio) {
    int i, j, d, head = 0, tail = 0;
    memset(terrain, T_UNSET, N_CELLS);

    for (i = 0; i < N_CELLS / 40 + 1; i++) {                       /* 지형 씨앗: 평지 30 / 들판 30 / 자갈 15 / 갈대 15 / 진흙 10 % */
        int cell = IDX(rngInt(MAP_ROWS), rngInt(MAP_COLS)), p = rngInt(100);
        if (terrain[cell] != T_UNSET) continue;
        terrain[cell] = p < 30 ? T_FLAT : p < 60 ? T_GRASS : p < 75 ? T_GRAVEL : p < 90 ? T_REED : T_MUD;
        queue[tail++] = cell;
    }
    while (head < tail) {                                          /* BFS로 동시에 번짐 (방향 순서를 섞어 경계를 구불구불하게) */
        int cell = queue[head++], r = cell / MAP_COLS, c = cell % MAP_COLS, order[4] = { 0, 1, 2, 3 };
        for (d = 3; d > 0; d--) { int k = rngInt(d + 1), t = order[d]; order[d] = order[k]; order[k] = t; }
        for (d = 0; d < 4; d++) {
            int nr = r + dr[order[d]], nc = c + dc[order[d]];
            if (!INSIDE(nr, nc) || terrain[IDX(nr, nc)] != T_UNSET) continue;
            terrain[IDX(nr, nc)] = terrain[cell];
            queue[tail++] = IDX(nr, nc);
        }
    }

    int target = (int)(wallRatio * N_CELLS), walls = 0, guard = 0;  /* 직사각형 벽을 목표 비율이 될 때까지 배치 */
    int maxSide = (MAP_ROWS < MAP_COLS ? MAP_ROWS : MAP_COLS) / 8; if (maxSide < 2) maxSide = 2;   /* 벽 한 변의 최대 길이 */
    while (walls < target && guard++ < 100000) {
        int h = 1 + rngInt(maxSide), w = 1 + rngInt(maxSide), r0 = rngInt(MAP_ROWS), c0 = rngInt(MAP_COLS);
        for (i = r0; i < r0 + h && i < MAP_ROWS; i++)
            for (j = c0; j < c0 + w && j < MAP_COLS; j++)
                if (terrain[IDX(i, j)] != T_WALL) { terrain[IDX(i, j)] = T_WALL; walls++; }
    }
}

/* =====================================================================================================
   [경로 위험도]  buildRiskCost()
   1) 모든 벽 칸을 거리 0으로 큐에 넣는 multi-source BFS로 칸마다 "가장 가까운 벽까지의 거리"를 O(V)에 구한다.
   2) 이동 가능 : 벽이 아니고 거리 > R_ROBOT        3) 칸 비용 w = 1 + ALPHA*R(지형) + BETA*C_obs(거리)
      C_obs : d >= D_SAFE 이면 0, d <= R_ROBOT 이면 1, 그 사이는 선형
   ===================================================================================================== */
static void buildRiskCost(void) {
    int i, d, head = 0, tail = 0;
    for (i = 0; i < N_CELLS; i++) {
        if (terrain[i] == T_WALL) { distObs[i] = 0; queue[tail++] = i; }
        else distObs[i] = 1000000;
    }
    while (head < tail) {
        int cell = queue[head++], r = cell / MAP_COLS, c = cell % MAP_COLS;
        for (d = 0; d < 4; d++) {
            int nr = r + dr[d], nc = c + dc[d];
            if (!INSIDE(nr, nc)) continue;
            if (distObs[IDX(nr, nc)] <= distObs[cell] + 1) continue;
            distObs[IDX(nr, nc)] = distObs[cell] + 1;
            queue[tail++] = IDX(nr, nc);
        }
    }
    for (i = 0; i < N_CELLS; i++) {
        double cObs = distObs[i] >= D_SAFE ? 0.0 : distObs[i] <= R_ROBOT ? 1.0 : (double)(D_SAFE - distObs[i]) / (D_SAFE - R_ROBOT);
        passable[i] = terrain[i] != T_WALL && distObs[i] > R_ROBOT;
        cellCost[i] = terrain[i] == T_WALL ? INF : 1.0 + ALPHA * RISK[terrain[i]] + BETA * cObs;
    }
}

/* start / goal : 통과 가능한 칸이면서 맨해튼 거리가 충분히 먼 두 칸 */
static int pickStartGoal(int *sr, int *sc, int *gr, int *gc) {
    for (int tries = 0; tries < 5000; tries++) {
        int a = rngInt(MAP_ROWS), b = rngInt(MAP_COLS), c = rngInt(MAP_ROWS), d = rngInt(MAP_COLS);
        if (!passable[IDX(a, b)] || !passable[IDX(c, d)] || abs(a - c) + abs(b - d) < (MAP_ROWS + MAP_COLS) / 2) continue;
        *sr = a; *sc = b; *gr = c; *gc = d;
        return 1;
    }
    return 0;
}

static double heuristic(int cell) {                    /* 맨해튼 거리 (모든 칸 비용 >= 1 이라 과대평가하지 않음) */
    return (double)(abs(cell / MAP_COLS - goalR) + abs(cell % MAP_COLS - goalC));
}

/* =====================================================================================================
   [버킷 큐]  bucketAstar()
   - 큐 항목 = (칸 번호, 넣을 때의 g). f는 g + H로 다시 계산한다. 같은 칸이 여러 번 들어갈 수 있고,
     낡은 항목(이미 확정됐거나 g가 더 좋아진 칸)은 꺼낼 때 버린다.
   - 버킷 수 = ceil(K*(wmax+1)) + 2 : OPEN의 f가 [fmin, fmin + wmax + 1] 안에 있어 원형으로 써도 key가 겹치지 않는다.
   - 한 버킷에 서로 다른 f(차이 > EPS)가 들어오면 "섞임" 표시 → 꺼낼 때 그 버킷을 훑어 실제 최소 f를 고른다.
   - 삽입 1024회마다 충돌률(섞임이 생긴 삽입 비율)이 1%를 넘고 K < K_CAP 이면 K를 10배로 올리고 key를 다시 계산한다.
   ===================================================================================================== */
typedef struct {
    int found, pathLen, expanded;
    int *path;               /* 칸 번호 (start → goal). 사용 후 free() */
    double cost;             /* 경로 비용 G(goal) */
    double timeMs;           /* 탐색 시간 */
    double finalK;           /* 끝났을 때의 배율 K */
} BucketResult;

static struct {
    int *cell, *next, used;                  /* 항목 풀 : 칸 번호, 같은 버킷의 다음 항목 */
    double *g;
    int *head, nb, live;                     /* 버킷별 첫 항목(-1이면 빔), 버킷 수, 큐 안의 항목 수 */
    char *mixed;                             /* 버킷에 서로 다른 f가 섞였는지 */
    double *ref, K, wmax;                    /* 버킷에 처음 들어온 항목의 f, 배율, 칸 비용 최댓값 */
    long long cur, winIns, winCol;           /* 현재 key, 충돌률을 재는 구간의 삽입 수 / 충돌 수 */
} Q;

static double entryF(int id) { return Q.g[id] + heuristic(Q.cell[id]); }
static long long keyOf(double f) { return (long long)floor(f * Q.K + EPS); }
static int stale(int id) { int c = Q.cell[id]; return closedF[c] || fabs(Q.g[id] - Gcost[c]) > EPS; }   /* 낡은 항목 : 이미 확정됐거나 g가 더 좋아진 칸 */

static void bqLink(int id) {
    double f = entryF(id);
    long long key = keyOf(f);
    if (key < Q.cur) key = Q.cur;                        /* f는 줄지 않으므로 더 작은 key는 부동소수점 오차 → 현재 버킷에 넣는다 */
    int b = (int)(key % Q.nb);
    if (Q.head[b] == -1) { Q.ref[b] = f; Q.mixed[b] = 0; }   /* 빈 버킷의 첫 항목 : 기준 f 저장, 섞임 해제 */
    else if (Q.mixed[b] || fabs(f - Q.ref[b]) > EPS) { Q.winCol++; Q.mixed[b] = 1; }
    Q.next[id] = Q.head[b]; Q.head[b] = id;
}

static void bqPush(int cell, double g) {
    int id = Q.used++;
    Q.cell[id] = cell; Q.g[id] = g;
    bqLink(id);
    Q.live++; Q.winIns++;
}

static int bqPop(void) {                                 /* 가장 작은 f의 항목 id. 큐가 비었으면 -1 */
    if (Q.live == 0) return -1;
    int b = (int)(Q.cur % Q.nb), id;
    while (Q.head[b] == -1) { Q.cur++; b = (int)(Q.cur % Q.nb); }     /* 빈 버킷은 건너뜀 */
    if (!Q.mixed[b]) { id = Q.head[b]; Q.head[b] = Q.next[id]; }
    else {                                               /* 섞인 버킷 : 실제 최소 f 선택 */
        int best = Q.head[b], bestPrev = -1, prev = -1;
        for (int p = Q.head[b]; p != -1; prev = p, p = Q.next[p])
            if (entryF(p) < entryF(best) - EPS) { best = p; bestPrev = prev; }
        id = best;
        if (bestPrev == -1) Q.head[b] = Q.next[id]; else Q.next[bestPrev] = Q.next[id];
    }
    Q.live--;
    return id;
}

static void bqRebuild(void) {                            /* K를 10배로 올리고 살아 있는 항목의 key를 다시 계산 */
    int *tmp = xalloc((size_t)Q.live + 1, sizeof *tmp), nt = 0, b, t;
    double fmin = 1e300;
    for (b = 0; b < Q.nb; b++)
        for (int p = Q.head[b]; p != -1; p = Q.next[p]) {
            if (stale(p)) continue;                                          /* 낡은 항목은 버림 */
            tmp[nt++] = p;
            if (entryF(p) < fmin) fmin = entryF(p);
        }
    if (nt > 0) {
        Q.K *= 10; Q.nb = (int)ceil(Q.K * (Q.wmax + 1.0)) + 2;
        for (b = 0; b < Q.nb; b++) { Q.head[b] = -1; Q.mixed[b] = 0; }
        Q.cur = keyOf(fmin);
        for (t = 0; t < nt; t++) bqLink(tmp[t]);
        Q.live = nt;
    }
    free(tmp);
}

static int bucketAstar(int sr, int sc, int gr, int gc, BucketResult *res) {
    int i, d, id, start = IDX(sr, sc), goal = IDX(gr, gc);
    memset(res, 0, sizeof *res);
    goalR = gr; goalC = gc;

    double wmax = 0;
    for (i = 0; i < N_CELLS; i++) {
        Gcost[i] = INF; closedF[i] = 0;
        if (passable[i] && cellCost[i] > wmax) wmax = cellCost[i];
    }
    int nbMax = (int)ceil(K_CAP * (wmax + 1.0)) + 2, pool = 4 * N_CELLS + 1;   /* 버킷 배열은 K가 K_CAP까지 커져도 되는 최대 크기로 한 번에, 항목 수는 (확장 수 × 4 + 1) 이하 */
    memset(&Q, 0, sizeof Q);
    Q.head = xalloc(nbMax, sizeof *Q.head); Q.mixed = xalloc(nbMax, 1); Q.ref = xalloc(nbMax, sizeof *Q.ref);
    Q.cell = xalloc(pool, sizeof *Q.cell); Q.next = xalloc(pool, sizeof *Q.next); Q.g = xalloc(pool, sizeof *Q.g);

    double t0 = nowMs();
    Q.K = 1.0; Q.wmax = wmax; Q.nb = (int)ceil(Q.K * (wmax + 1.0)) + 2;
    for (i = 0; i < Q.nb; i++) Q.head[i] = -1;
    Q.cur = keyOf(heuristic(start));
    Gcost[start] = 0.0; parentOf[start] = start;
    bqPush(start, 0.0); Q.winIns = Q.winCol = 0;

    while ((id = bqPop()) != -1) {
        int cell = Q.cell[id], r = cell / MAP_COLS, c = cell % MAP_COLS;
        double g = Q.g[id];
        if (stale(id)) continue;                                      /* 낡은 항목 */
        if (cell == goal) { res->found = 1; res->cost = g; break; }
        closedF[cell] = 1; res->expanded++;
        for (d = 0; d < 4; d++) {
            int nr = r + dr[d], nc = c + dc[d], n = IDX(nr, nc);
            if (!INSIDE(nr, nc) || !passable[n] || closedF[n]) continue;
            double ng = g + cellCost[n];
            if (ng >= Gcost[n] - EPS) continue;                       /* 개선 없음 */
            Gcost[n] = ng; parentOf[n] = cell;
            bqPush(n, ng);
        }
        if (Q.winIns >= 1024) {                                       /* 충돌률 확인 → 필요하면 K 상향 */
            if ((double)Q.winCol / Q.winIns > 0.01 && Q.K < K_CAP) bqRebuild();
            Q.winIns = Q.winCol = 0;
        }
    }
    res->timeMs = nowMs() - t0;
    res->finalK = Q.K;

    if (res->found) {                                                 /* 경로 복원 : parent를 goal에서 start까지 거슬러 올라감 */
        int p, k, n = 1;
        for (p = goal; p != start; p = parentOf[p]) n++;
        res->path = xalloc(n, sizeof *res->path); res->pathLen = n;
        for (p = goal, k = n - 1; k >= 0; p = parentOf[p], k--) res->path[k] = p;
    }
    free(Q.head); free(Q.mixed); free(Q.ref); free(Q.cell); free(Q.next); free(Q.g);
    return res->found;
}

/* =====================================================================================================
   결과 출력
   ===================================================================================================== */
static void printResult(const BucketResult *res, int sr, int sc, int gr, int gc) {
    static unsigned char mark[N_CELLS];                               /* 경로 위의 칸 표시 (지도 출력용) */
    int k, minClear = 1000000;
    double riskSum = 0;
    for (k = 0; k < res->pathLen; k++) {
        int i = res->path[k];
        mark[i] = 1;
        if (distObs[i] < minClear) minClear = distObs[i];
        if (k > 0) riskSum += RISK[terrain[i]];                       /* start 칸은 "들어간" 칸이 아니므로 제외 */
    }
    printf("[POA 최종] map %d x %d, α=%.1f, β=%.1f, 로봇 반지름 %d칸, 안전거리 %d칸\n", MAP_ROWS, MAP_COLS, ALPHA, BETA, R_ROBOT, D_SAFE);
    printf("start = (%d,%d), goal = (%d,%d)\n", sr, sc, gr, gc);

    if (MAP_ROWS <= 64 && MAP_COLS <= 64) {                           /* 작은 map만 지도를 그림 */
        printf("\n. 평지  , 들판  : 자갈  \" 갈대  ~ 진흙  # 벽  * 경로  S start  G goal\n");
        for (int r = 0; r < MAP_ROWS; r++) {
            for (int c = 0; c < MAP_COLS; c++) {
                int i = IDX(r, c);
                printf("%c ", i == IDX(sr, sc) ? 'S' : i == IDX(gr, gc) ? 'G' : terrain[i] == T_WALL ? '#' : mark[i] ? '*' : TERRAIN_CHAR[terrain[i]]);
            }
            printf("\n");
        }
    }
    printf("\n이동 횟수        : %d\n", res->pathLen - 1);
    printf("경로 비용        : %.4f\n", res->cost);
    printf("지형 위험도 합   : %.2f\n", riskSum);
    printf("벽까지 최소 이격 : %d칸\n", minClear);
    printf("확장 node 수     : %d\n", res->expanded);
    printf("최종 배율 K      : %g\n", res->finalK);
    printf("탐색 시간        : %.4f ms\n", res->timeMs);
}

int main(void) {
    BucketResult res;
    int sr = 0, sc = 0, gr = 0, gc = 0, tries;
    srand((unsigned)time(NULL));

    for (tries = 0; tries < 100; tries++) {                           /* 경로가 없는 map이면 새 map으로 다시 */
        generateMap(WALL_RATIO);                                      /* 랜덤 map */
        buildRiskCost();                                              /* 경로 위험도 */
        if (pickStartGoal(&sr, &sc, &gr, &gc) && bucketAstar(sr, sc, gr, gc, &res)) break;   /* 버킷 큐 A* */
    }
    if (tries == 100) { fprintf(stderr, "경로가 있는 map을 만들지 못했습니다. WALL_RATIO를 낮춰 보세요.\n"); return 1; }

    printResult(&res, sr, sc, gr, gc);
    free(res.path);
    return 0;
}
