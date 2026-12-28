/* =====================================================================================================
   [2차 연구과제] MVP 1 : 지형 위험도 + 장애물 이격 비용을 반영한 A* (Cost-aware A*)

   간선 비용 : w(u,v) = l(u,v) * [ 1 + alpha * R(v) + beta * C_obs(v) ]
     - l(u,v)   : 이동 거리 (4방향 grid이므로 항상 1)
     - R(v)     : 도착 칸 v의 지형 위험도 (0 ~ 1)
     - C_obs(v) : 도착 칸 v의 장애물 이격 비용 (장애물에 가까울수록 1에 가까움, 0 ~ 1)
     - alpha, beta : 각 비용의 가중치 (alpha = beta = 0 이면 1차 과제의 기존 A*와 동일)

   w >= 1 이 항상 성립하므로 맨해튼 거리 휴리스틱은 admissible + consistent 조건을 만족한다.
   따라서 closed node를 다시 열지 않아도 "설계한 비용함수 기준"의 최적 경로가 보장된다.

   실행 방법
     gcc -O2 -o astar_cost astar_cost.c -lm
     ./astar_cost demo          : 20x20 랜덤 map에서 기존 A*와 개선 A*의 경로를 그림으로 비교
     ./astar_cost exp [N]       : map 크기별 N개(기본 100)의 랜덤 map으로 비교 실험, results.csv 저장
   ===================================================================================================== */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#ifdef _WIN32
#include <windows.h>
#endif

#define MAXR 2048
#define MAXC 2048
#define MAXN (MAXR * MAXC)
#define INF  1e18
#define EPS  1e-9

/* ------------------------------------------------ 지형 정의 ------------------------------------------------
   지형 코드별 위험도 R. 공인된 표준값은 없으므로 "위험 요인의 순서"를 근거로 정하고,
   수치는 alpha 민감도 실험으로 정당화한다. */
enum { T_FLAT = 0, T_GRASS = 1, T_GRAVEL = 2, T_REED = 3, T_MUD = 4, T_WALL = 9 };
static const double RISK[5]   = { 0.0,  0.2,  0.5,  0.8,  1.0 };   // 평지, 들판, 자갈, 갈대, 진흙
static const char  *TNAME[5]  = { "평지", "들판", "자갈", "갈대", "진흙" };
static const char   TERRAIN_CHAR[5] = { '.', ',', ':', '"', '~' };    // 출력용 문자

/* ------------------------------------------------ 전역 상태 ------------------------------------------------ */
int ROWS, COLS;
int    terrain[MAXR][MAXC];   // 각 칸의 지형 코드 (T_WALL = 벽)
int    distObs[MAXR][MAXC];   // 가장 가까운 벽까지의 거리(칸). multi-source BFS로 계산
int    passable[MAXR][MAXC];  // 1이면 이동 가능 (벽이 아니고, 팽창 영역 밖)
double cellCost[MAXR][MAXC];  // 이 칸으로 "들어갈 때"의 비용 w = 1 + alpha*R + beta*C_obs

/* A* 상태 배열 : 1차 코드와 동일한 역할, 비용이 소수가 되었으므로 G/F는 double */
double G[MAXR][MAXC], F[MAXR][MAXC];
int parentR[MAXR][MAXC], parentC[MAXR][MAXC];
int isOpen[MAXR][MAXC], isClosed[MAXR][MAXC];

int dr[4] = { -1, 1, 0, 0 };
int dc[4] = { 0, 0, -1, 1 };

/* ------------------------------------------------ 실험 설정 ------------------------------------------------
   inflate : 1이면 로봇 반지름(rRobot) 이내의 칸을 통과 불가로 처리 (configuration space)
   rRobot  : 로봇 반지름(칸).  d <= rRobot 이면 충돌
   dSafe   : 이 거리 이상 떨어지면 이격 비용 0 */
typedef struct {
    const char *name;
    double alpha, beta;
    int inflate;
} Config;

int R_ROBOT = 1;
int D_SAFE  = 4;

/* ------------------------------------------------ 난수 ------------------------------------------------
   실행할 때마다 다른 map이 나오도록 main에서 srand(time(NULL))로 초기화한다. */
int rngInt(int n) { return rand() % n; }      // 0 ~ n-1

/* ------------------------------------------------ 시간 측정 ------------------------------------------------ */
double nowMs(void) {
#ifdef _WIN32
    LARGE_INTEGER f, t;
    QueryPerformanceFrequency(&f); QueryPerformanceCounter(&t);
    return (double)t.QuadPart * 1000.0 / (double)f.QuadPart;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec * 1000.0 + ts.tv_nsec / 1e6;
#endif
}

/* =====================================================================================================
   랜덤 지형 map 생성기
   1) 지형 영역 : 씨앗 칸 여러 개에 지형을 지정한 뒤, BFS로 동시에 번져 나가게 하여 덩어리진 지형을 만든다.
                 (칸마다 무작위로 뿌리면 점박이처럼 흩어져 현실적이지 않음)
   2) 벽       : 무작위 크기의 직사각형 벽을 목표 비율(wallRatio)이 될 때까지 배치한다.
   ===================================================================================================== */
int qR[MAXN], qC[MAXN];   // BFS용 큐 (지형 생성, 거리 계산에서 공용)

void generateMap(int rows, int cols, double wallRatio) {
    int i, j, d;
    ROWS = rows; COLS = cols;

    for (i = 0; i < ROWS; i++)
        for (j = 0; j < COLS; j++) terrain[i][j] = -1;      // -1 : 아직 지형 미정

    /* 1) 씨앗 배치 : 지형별 비율 (평지 30, 들판 30, 자갈 15, 갈대 15, 진흙 10 %) */
    int numSeeds = (ROWS * COLS) / 40 + 1;
    int head = 0, tail = 0;
    for (i = 0; i < numSeeds; i++) {
        int r = rngInt(ROWS), c = rngInt(COLS);
        if (terrain[r][c] != -1) continue;
        int p = rngInt(100), t;
        if (p < 30) t = T_FLAT; else if (p < 60) t = T_GRASS; else if (p < 75) t = T_GRAVEL;
        else if (p < 90) t = T_REED; else t = T_MUD;
        terrain[r][c] = t;
        qR[tail] = r; qC[tail] = c; tail++;
    }
    /* BFS 확산 : 방향 순서를 매번 섞어 영역 경계가 직선이 되지 않도록 함 */
    while (head < tail) {
        int r = qR[head], c = qC[head]; head++;
        int order[4] = { 0, 1, 2, 3 };
        for (d = 3; d > 0; d--) { int k = rngInt(d + 1), t = order[d]; order[d] = order[k]; order[k] = t; }
        for (d = 0; d < 4; d++) {
            int nr = r + dr[order[d]], nc = c + dc[order[d]];
            if (nr < 0 || nr >= ROWS || nc < 0 || nc >= COLS) continue;
            if (terrain[nr][nc] != -1) continue;
            terrain[nr][nc] = terrain[r][c];
            qR[tail] = nr; qC[tail] = nc; tail++;
        }
    }

    /* 2) 직사각형 벽 배치 */
    int target = (int)(wallRatio * ROWS * COLS), walls = 0, guard = 0;
    int maxSide = ROWS / 8 > 2 ? ROWS / 8 : 2;
    while (walls < target && guard++ < 100000) {
        int h = 1 + rngInt(maxSide), w = 1 + rngInt(maxSide);
        int r0 = rngInt(ROWS), c0 = rngInt(COLS);
        for (i = r0; i < r0 + h && i < ROWS; i++)
            for (j = c0; j < c0 + w && j < COLS; j++)
                if (terrain[i][j] != T_WALL) { terrain[i][j] = T_WALL; walls++; }
    }
}

/* =====================================================================================================
   장애물 거리 계산 : multi-source BFS
   모든 벽 칸을 거리 0으로 큐에 한 번에 넣고 BFS를 돌리면, 각 칸의 "가장 가까운 벽까지의 거리"를
   O(V)에 구할 수 있다. (4방향 BFS이므로 거리는 맨해튼 거리 기준)
   ===================================================================================================== */
void computeObstacleDistance(void) {
    int i, j, d, head = 0, tail = 0;
    for (i = 0; i < ROWS; i++)
        for (j = 0; j < COLS; j++) {
            if (terrain[i][j] == T_WALL) { distObs[i][j] = 0; qR[tail] = i; qC[tail] = j; tail++; }
            else distObs[i][j] = 1000000;                    // 벽이 없으면 매우 먼 것으로 취급
        }
    while (head < tail) {
        int r = qR[head], c = qC[head]; head++;
        for (d = 0; d < 4; d++) {
            int nr = r + dr[d], nc = c + dc[d];
            if (nr < 0 || nr >= ROWS || nc < 0 || nc >= COLS) continue;
            if (distObs[nr][nc] <= distObs[r][c] + 1) continue;
            distObs[nr][nc] = distObs[r][c] + 1;
            qR[tail] = nr; qC[tail] = nc; tail++;
        }
    }
}

/* 장애물 이격 비용 C_obs(d) : rRobot < d < dSafe 구간에서 선형으로 감소 */
double obstacleCost(int d) {
    if (d >= D_SAFE) return 0.0;
    if (d <= R_ROBOT) return 1.0;
    return (double)(D_SAFE - d) / (double)(D_SAFE - R_ROBOT);
}

/* 설정(cfg)에 맞게 이동 가능 여부와 칸별 비용을 미리 계산 */
void prepareCost(const Config *cfg) {
    int i, j;
    for (i = 0; i < ROWS; i++)
        for (j = 0; j < COLS; j++) {
            if (terrain[i][j] == T_WALL) { passable[i][j] = 0; cellCost[i][j] = INF; continue; }
            passable[i][j] = cfg->inflate ? (distObs[i][j] > R_ROBOT) : 1;
            cellCost[i][j] = 1.0 + cfg->alpha * RISK[terrain[i][j]]
                                 + cfg->beta  * obstacleCost(distObs[i][j]);
        }
}

/* H(n) : 맨해튼 거리. 모든 칸의 비용이 1 이상이므로 실제 최소 비용을 과대평가하지 않음 */
double H(int r, int c, int gr, int gc) {
    return (double)(abs(r - gr) + abs(c - gc));
}

/* =====================================================================================================
   open list : 배열 기반 최소 힙 (1차 코드와 동일 구조, f가 double로 바뀜)
   동점 처리(tie-breaking) : f가 같으면 g가 큰(= goal에 더 가까이 간) node를 먼저 꺼낸다.
   이렇게 하면 같은 최적 경로를 찾되 불필요한 확장이 줄어든다.
   ===================================================================================================== */
typedef struct { int r, c; double f, g; } Item;
Item heap[4 * MAXN + 16];
int heapSize = 0;

int lessItem(const Item *a, const Item *b) {
    if (a->f < b->f - EPS) return 1;
    if (a->f > b->f + EPS) return 0;
    return a->g > b->g;
}

void heapPush(int r, int c, double f, double g) {
    int i = heapSize++;
    heap[i].r = r; heap[i].c = c; heap[i].f = f; heap[i].g = g;
    while (i > 0) {
        int par = (i - 1) / 2;
        if (!lessItem(&heap[i], &heap[par])) break;
        Item t = heap[par]; heap[par] = heap[i]; heap[i] = t;
        i = par;
    }
}

Item heapPop(void) {
    Item top = heap[0];
    heap[0] = heap[--heapSize];
    int i = 0;
    for (;;) {
        int l = 2 * i + 1, r = 2 * i + 2, s = i;
        if (l < heapSize && lessItem(&heap[l], &heap[s])) s = l;
        if (r < heapSize && lessItem(&heap[r], &heap[s])) s = r;
        if (s == i) break;
        Item t = heap[i]; heap[i] = heap[s]; heap[s] = t;
        i = s;
    }
    return top;
}

/* =====================================================================================================
   A* 탐색 결과
   ===================================================================================================== */
typedef struct {
    int found;
    int pathLen;              // path에 포함된 칸 수 (start, goal 포함)
    int pathR[MAXN], pathC[MAXN];
    double cost;              // 설정된 비용함수 기준 총 비용 G(goal)
    int expanded;             // closed 처리된 node 수
    double timeMs;            // 탐색 시간
} Result;

void astar(int sr, int sc, int gr, int gc, Result *res) {
    int i, j, d;
    double t0;

    /* 초기화 */
    for (i = 0; i < ROWS; i++)
        for (j = 0; j < COLS; j++) {
            G[i][j] = INF; F[i][j] = INF;
            isOpen[i][j] = 0; isClosed[i][j] = 0;
        }
    t0 = nowMs();                                   /* 칸 배열 초기화 이후부터 측정 */
    heapSize = 0;
    res->found = 0; res->pathLen = 0; res->expanded = 0; res->cost = INF;

    if (!passable[sr][sc] || !passable[gr][gc]) { res->timeMs = nowMs() - t0; return; }

    /* 1. start node 삽입 : G = 0, F = H */
    G[sr][sc] = 0.0;
    F[sr][sc] = H(sr, sc, gr, gc);
    parentR[sr][sc] = sr; parentC[sr][sc] = sc;
    isOpen[sr][sc] = 1;
    heapPush(sr, sc, F[sr][sc], 0.0);

    while (heapSize > 0) {
        /* 4. F 최소 node 추출 */
        Item cur = heapPop();
        int r = cur.r, c = cur.c;
        if (isClosed[r][c]) continue;                    // 이미 확정된 node의 오래된 항목은 무시
        if (cur.g > G[r][c] + EPS) continue;             // 더 좋은 G로 갱신되기 전의 오래된 항목 무시
        isOpen[r][c] = 0;

        /* 5. goal 도달 시 종료 */
        if (r == gr && c == gc) { res->found = 1; break; }

        /* 6. closed로 확정 */
        isClosed[r][c] = 1;
        res->expanded++;

        /* 7~8. 이웃 확장 : 비용이 칸마다 다르다는 것만 1차와 다름 */
        for (d = 0; d < 4; d++) {
            int nr = r + dr[d], nc = c + dc[d];
            if (nr < 0 || nr >= ROWS || nc < 0 || nc >= COLS) continue;
            if (!passable[nr][nc]) continue;
            if (isClosed[nr][nc]) continue;

            double tentativeG = G[r][c] + cellCost[nr][nc];   // w(u,v) = 1 * [1 + aR(v) + bC(v)]
            if (isOpen[nr][nc] && tentativeG >= G[nr][nc] - EPS) continue;   // 8-1. 개선 없음

            G[nr][nc] = tentativeG;                            // 8-2. 갱신 또는 새로 open
            F[nr][nc] = tentativeG + H(nr, nc, gr, gc);
            parentR[nr][nc] = r; parentC[nr][nc] = c;
            isOpen[nr][nc] = 1;
            heapPush(nr, nc, F[nr][nc], tentativeG);
        }
    }

    /* 경로 복원 : parent를 goal에서 start까지 거슬러 올라간 뒤 뒤집는다 (재귀 대신 반복문) */
    if (res->found) {
        int r = gr, c = gc, n = 0;
        while (1) {
            res->pathR[n] = r; res->pathC[n] = c; n++;
            if (r == sr && c == sc) break;
            int pr = parentR[r][c], pc = parentC[r][c];
            r = pr; c = pc;
        }
        for (i = 0; i < n / 2; i++) {
            int t = res->pathR[i]; res->pathR[i] = res->pathR[n - 1 - i]; res->pathR[n - 1 - i] = t;
            t = res->pathC[i]; res->pathC[i] = res->pathC[n - 1 - i]; res->pathC[n - 1 - i] = t;
        }
        res->pathLen = n;
        res->cost = G[gr][gc];
    }
    res->timeMs = nowMs() - t0;
}

/* =====================================================================================================
   경로 평가 : 모든 설정의 경로를 "같은 잣대"로 비교하기 위한 공통 지표
     steps      : 이동 횟수 (경로 길이)
     riskSum    : 지나간 칸들의 지형 위험도 합 (start 제외)
     minClear   : 경로상 가장 가까운 벽까지의 거리 (클수록 안전)
     unsafe     : 로봇 반지름 이내(d <= rRobot)로 벽에 붙은 칸 수 → 실제 로봇이라면 충돌
     fullCost   : 개선 비용함수(alpha=3, beta=2)로 다시 계산한 총 비용 (통합 지표)
   ===================================================================================================== */
typedef struct { int steps; double riskSum; int minClear; int unsafe; double fullCost; } Metrics;

Metrics evaluatePath(const Result *res, double evalAlpha, double evalBeta) {
    Metrics m; int k;
    m.steps = res->pathLen - 1; m.riskSum = 0; m.minClear = 1000000; m.unsafe = 0; m.fullCost = 0;
    for (k = 0; k < res->pathLen; k++) {
        int r = res->pathR[k], c = res->pathC[k];
        if (distObs[r][c] < m.minClear) m.minClear = distObs[r][c];
        if (distObs[r][c] <= R_ROBOT) m.unsafe++;
        if (k == 0) continue;
        m.riskSum  += RISK[terrain[r][c]];
        m.fullCost += 1.0 + evalAlpha * RISK[terrain[r][c]] + evalBeta * obstacleCost(distObs[r][c]);
    }
    return m;
}

/* start / goal 선택 : 팽창 기준으로도 이동 가능하고, 맨해튼 거리가 충분히 먼 두 칸 */
int pickStartGoal(int *sr, int *sc, int *gr, int *gc) {
    int tries;
    int minDist = (ROWS + COLS) / 2;
    for (tries = 0; tries < 5000; tries++) {
        int a = rngInt(ROWS), b = rngInt(COLS), c = rngInt(ROWS), d = rngInt(COLS);
        if (terrain[a][b] == T_WALL || terrain[c][d] == T_WALL) continue;
        if (distObs[a][b] <= R_ROBOT || distObs[c][d] <= R_ROBOT) continue;
        if (abs(a - c) + abs(b - d) < minDist) continue;
        *sr = a; *sc = b; *gr = c; *gc = d;
        return 1;
    }
    return 0;
}

/* =====================================================================================================
   비교할 설정 (ablation) : 개선 요소를 하나씩 추가
   ===================================================================================================== */
Config CONFIGS[] = {
    { "Base",     0.0, 0.0, 0 },   // 1차 과제의 기존 A* (균일 비용, 팽창 없음)
    { "Inflate",  0.0, 0.0, 1 },   // + 로봇 반지름만큼 장애물 팽창
    { "Risk",     3.0, 0.0, 1 },   // + 지형 위험도
    { "Full",     3.0, 2.0, 1 },   // + 장애물 이격 비용 (MVP 1 최종)
};
#define NCFG ((int)(sizeof(CONFIGS) / sizeof(CONFIGS[0])))
#define EVAL_ALPHA 3.0
#define EVAL_BETA  2.0

Result results[NCFG];   // 큰 구조체이므로 전역에 둠

/* ------------------------------------------------ demo 모드 ------------------------------------------------ */
void printMapWithPath(const Result *res, int sr, int sc, int gr, int gc) {
    static char mark[MAXR][MAXC];
    int i, j, k;
    memset(mark, 0, sizeof(mark));
    for (k = 0; k < res->pathLen; k++) mark[res->pathR[k]][res->pathC[k]] = 1;
    for (i = 0; i < ROWS; i++) {
        for (j = 0; j < COLS; j++) {
            char ch;
            if (i == sr && j == sc) ch = 'S';
            else if (i == gr && j == gc) ch = 'G';
            else if (terrain[i][j] == T_WALL) ch = '#';
            else if (mark[i][j]) ch = '*';
            else ch = TERRAIN_CHAR[terrain[i][j]];
            printf("%c ", ch);
        }
        printf("\n");
    }
}

void runDemo(void) {
    int sr, sc, gr, gc, k;
    generateMap(20, 20, 0.12);
    computeObstacleDistance();
    if (!pickStartGoal(&sr, &sc, &gr, &gc)) { printf("start/goal 선택 실패\n"); return; }

    printf("[입력] 20 x 20 지형 map  (S=start, G=goal, #=벽, *=경로)\n");
    printf("지형 : ");
    for (k = 0; k < 5; k++) printf("%c=%s(R=%.1f)  ", TERRAIN_CHAR[k], TNAME[k], RISK[k]);
    printf("\nstart = (%d,%d), goal = (%d,%d), 로봇 반지름 = %d칸, 안전거리 = %d칸\n\n", sr, sc, gr, gc, R_ROBOT, D_SAFE);

    for (k = 0; k < NCFG; k++) {
        prepareCost(&CONFIGS[k]);
        astar(sr, sc, gr, gc, &results[k]);
        printf("==== [%s] alpha=%.1f, beta=%.1f, 팽창=%s ====\n",
               CONFIGS[k].name, CONFIGS[k].alpha, CONFIGS[k].beta, CONFIGS[k].inflate ? "O" : "X");
        if (!results[k].found) { printf("경로 없음 (확장 node 수 = %d)\n\n", results[k].expanded); continue; }
        printMapWithPath(&results[k], sr, sc, gr, gc);
        Metrics m = evaluatePath(&results[k], EVAL_ALPHA, EVAL_BETA);
        printf("이동 횟수 = %d, 위험도 합 = %.1f, 최소 이격 = %d칸, 충돌 위험 칸 = %d, 통합 비용 = %.2f, 확장 node = %d\n\n",
               m.steps, m.riskSum, m.minClear, m.unsafe, m.fullCost, results[k].expanded);
    }
}

/* ------------------------------------------------ exp 모드 ------------------------------------------------
   map 크기 32, 64, 128 각각 N개의 랜덤 map에서 모든 설정을 실행하고 results.csv로 저장.
   요약 통계는 "모든 설정이 경로를 찾은 map"만으로 평균을 내어 공정하게 비교한다. */
void runExperiment(int N) {
    int sizes[3] = { 32, 64, 128 };
    int s, m, k;
    FILE *fp = fopen("results.csv", "w");
    if (!fp) { printf("results.csv 생성 실패\n"); return; }
    fprintf(fp, "size,map_id,config,found,steps,cost,risk_sum,min_clear,unsafe,full_cost,expanded,time_ms\n");

    for (s = 0; s < 3; s++) {
        int sz = sizes[s];
        int foundCnt[NCFG] = { 0 }, validMaps = 0;
        double sumSteps[NCFG] = { 0 }, sumRisk[NCFG] = { 0 }, sumClear[NCFG] = { 0 }, sumUnsafe[NCFG] = { 0 };
        double sumFull[NCFG] = { 0 }, sumExp[NCFG] = { 0 }, sumTime[NCFG] = { 0 };

        for (m = 0; m < N; m++) {
            int sr, sc, gr, gc, allFound = 1;
            Metrics mt[NCFG];
            generateMap(sz, sz, 0.15);
            computeObstacleDistance();
            if (!pickStartGoal(&sr, &sc, &gr, &gc)) continue;

            for (k = 0; k < NCFG; k++) {
                prepareCost(&CONFIGS[k]);
                astar(sr, sc, gr, gc, &results[k]);
                if (results[k].found) {
                    foundCnt[k]++;
                    mt[k] = evaluatePath(&results[k], EVAL_ALPHA, EVAL_BETA);
                    fprintf(fp, "%d,%d,%s,1,%d,%.4f,%.4f,%d,%d,%.4f,%d,%.5f\n", sz, m, CONFIGS[k].name,
                            mt[k].steps, results[k].cost, mt[k].riskSum, mt[k].minClear, mt[k].unsafe,
                            mt[k].fullCost, results[k].expanded, results[k].timeMs);
                } else {
                    allFound = 0;
                    fprintf(fp, "%d,%d,%s,0,,,,,,,%d,%.5f\n", sz, m, CONFIGS[k].name,
                            results[k].expanded, results[k].timeMs);
                }
            }
            if (!allFound) continue;
            validMaps++;
            for (k = 0; k < NCFG; k++) {
                sumSteps[k] += mt[k].steps;  sumRisk[k] += mt[k].riskSum;
                sumClear[k] += mt[k].minClear; sumUnsafe[k] += mt[k].unsafe;
                sumFull[k]  += mt[k].fullCost; sumExp[k] += results[k].expanded;
                sumTime[k]  += results[k].timeMs;
            }
        }

        printf("\n==== map %d x %d : 랜덤 map %d개 중 모든 설정이 경로를 찾은 map %d개 평균 ====\n", sz, sz, N, validMaps);
        printf("%-8s %7s %8s %9s %8s %10s %9s %9s %9s\n",
               "설정", "성공률", "이동횟수", "위험도합", "최소이격", "충돌위험칸", "통합비용", "확장node", "시간(ms)");
        for (k = 0; k < NCFG; k++) {
            double v = validMaps > 0 ? validMaps : 1;
            printf("%-8s %6.1f%% %8.1f %9.2f %8.2f %10.2f %9.2f %9.1f %9.4f\n", CONFIGS[k].name,
                   100.0 * foundCnt[k] / N, sumSteps[k] / v, sumRisk[k] / v, sumClear[k] / v,
                   sumUnsafe[k] / v, sumFull[k] / v, sumExp[k] / v, sumTime[k] / v);
        }
    }
    fclose(fp);
    printf("\n전체 결과를 results.csv에 저장했습니다.\n");
}

int old_main(int argc, char **argv) {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
#endif
    srand((unsigned)time(NULL));
    if (argc >= 2 && strcmp(argv[1], "exp") == 0) {
        int N = (argc >= 3) ? atoi(argv[2]) : 100;
        if (N <= 0) N = 100;
        runExperiment(N);
    } else {
        runDemo();
    }
    return 0;
}
