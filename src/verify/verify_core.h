/* =====================================================================================================
   poa_final.c 검증 프로그램 (check_view 8장).
   poa_final.c의 사본(MAP_ROWS/MAP_COLS/ALPHA/BETA/K_CAP 값만 바뀜)을 main 이름만 바꿔 그대로 #include 한 뒤,
   같은 map·같은 비용 배열로 독립 구현(L1 거리 변환, Dijkstra)과 대조한다. poa_final.c의 함수는 하나도 바꾸지 않는다.
   사용법 :  verify run  <out.csv> <seed 시작> <seed 끝(미포함)>      map(seed)마다 한 줄씩 검사 결과 기록
             verify dump <seed> <out.txt>                           한 map의 지형·start·goal·경로를 저장(그림용)
   ===================================================================================================== */

typedef struct { double g; int cell; } HE;
static HE *hp;  static int hn;                           /* Dijkstra용 이진 힙 */
static double *dD;  static unsigned char *doneF;         /* Dijkstra의 g, 확정 여부 */
static int *dRef, *vstamp;                               /* 독립 L1 거리, 경로 중복 검사용 표시 */

static void hpush(double g, int cell) {
    int i = hn++;
    while (i > 0) { int p = (i - 1) / 2; if (hp[p].g <= g) break; hp[i] = hp[p]; i = p; }
    hp[i].g = g; hp[i].cell = cell;
}
static HE hpop(void) {
    HE top = hp[0], last = hp[--hn];
    if (hn == 0) return top;
    int i = 0;
    for (;;) {
        int l = 2 * i + 1, r = l + 1, m;
        if (l >= hn) break;
        m = (r < hn && hp[r].g < hp[l].g) ? r : l;
        if (hp[m].g >= last.g) break;
        hp[i] = hp[m]; i = m;
    }
    hp[i] = last;
    return top;
}

typedef struct { int found, expanded; double cost; } DijRes;
static DijRes dijkstra(int start, int goal) {            /* 같은 passable·cellCost 위의 일반 Dijkstra (휴리스틱 없음) */
    DijRes r = { 0, 0, 0.0 };
    for (int i = 0; i < N_CELLS; i++) { dD[i] = INF; doneF[i] = 0; }
    hn = 0; dD[start] = 0.0; hpush(0.0, start);
    while (hn > 0) {
        HE e = hpop(); int u = e.cell;
        if (doneF[u] || e.g > dD[u] + EPS) continue;
        if (u == goal) { r.found = 1; r.cost = e.g; break; }
        doneF[u] = 1; r.expanded++;
        for (int d = 0; d < 4; d++) {
            int nr = u / MAP_COLS + dr[d], nc = u % MAP_COLS + dc[d], n = IDX(nr, nc);
            if (!INSIDE(nr, nc) || !passable[n] || doneF[n]) continue;
            double ng = e.g + cellCost[n];
            if (ng < dD[n] - EPS) { dD[n] = ng; hpush(ng, n); }
        }
    }
    return r;
}

/* buildRiskCost 검사 ①: 벽까지 거리 — 두 번 훑는 L1 거리 변환(BFS와 다른 알고리즘)과 모든 칸에서 같은지 */
static int checkDist(void) {
    int r, c, ok = 1;
    for (int i = 0; i < N_CELLS; i++) dRef[i] = terrain[i] == T_WALL ? 0 : 1000000;
    for (r = 0; r < MAP_ROWS; r++) for (c = 0; c < MAP_COLS; c++) {
        int i = IDX(r, c);
        if (r > 0 && dRef[i - MAP_COLS] + 1 < dRef[i]) dRef[i] = dRef[i - MAP_COLS] + 1;
        if (c > 0 && dRef[i - 1] + 1 < dRef[i]) dRef[i] = dRef[i - 1] + 1;
    }
    for (r = MAP_ROWS - 1; r >= 0; r--) for (c = MAP_COLS - 1; c >= 0; c--) {
        int i = IDX(r, c);
        if (r < MAP_ROWS - 1 && dRef[i + MAP_COLS] + 1 < dRef[i]) dRef[i] = dRef[i + MAP_COLS] + 1;
        if (c < MAP_COLS - 1 && dRef[i + 1] + 1 < dRef[i]) dRef[i] = dRef[i + 1] + 1;
    }
    for (int i = 0; i < N_CELLS; i++) if (dRef[i] != distObs[i]) { ok = 0; break; }
    return ok;
}

/* buildRiskCost 검사 ②: 통과 가능 여부와 칸 비용 — 3.1의 식을 다시 계산한 값과 같은지(벽은 통과 불가) */
static int checkCost(void) {
    for (int i = 0; i < N_CELLS; i++) {
        int pass = terrain[i] != T_WALL && dRef[i] > R_ROBOT;
        if ((passable[i] != 0) != pass) return 0;
        if (terrain[i] == T_WALL) continue;
        double x = (double)(D_SAFE - dRef[i]) / (double)(D_SAFE - R_ROBOT);
        double cobs = x < 0.0 ? 0.0 : x > 1.0 ? 1.0 : x;
        double w = 1.0 + ALPHA * RISK[terrain[i]] + BETA * cobs;
        if (pass && fabs(cellCost[i] - w) > 1e-12) return 0;
    }
    return 1;
}

/* 휴리스틱 검사: 모든 이동 u→v (둘 다 통과 가능)에서 h(u) <= h(v) + w(v) 인지. 어긴 이동 수를 돌려준다. */
static long long checkConsistent(void) {
    long long bad = 0;
    for (int u = 0; u < N_CELLS; u++) {
        if (!passable[u]) continue;
        for (int d = 0; d < 4; d++) {
            int nr = u / MAP_COLS + dr[d], nc = u % MAP_COLS + dc[d], v = IDX(nr, nc);
            if (!INSIDE(nr, nc) || !passable[v]) continue;
            if (heuristic(u) > heuristic(v) + cellCost[v] + 1e-12) bad++;
        }
    }
    return bad;
}

typedef struct {
    int pair, distOk, costOk, found, dijFound, steps, pathOk, minClear, collCells, nearCells, expanded, dijExpanded, consistentBad;
    double cost, dijCost, recostErr, riskSum, finalK, wmax;
    int poolUsed, nbUsed, nbCap, wallCells;
} Row;

static void runOne(unsigned seed, Row *o, BucketResult *res, int *sr, int *sc, int *gr, int *gc) {
    memset(o, 0, sizeof *o);
    srand(seed);
    generateMap(WALL_RATIO);
    buildRiskCost();
    for (int i = 0; i < N_CELLS; i++) if (terrain[i] == T_WALL) o->wallCells++;
    o->distOk = checkDist(); o->costOk = checkCost();
    o->pair = pickStartGoal(sr, sc, gr, gc);
    memset(res, 0, sizeof *res);
    if (!o->pair) { o->found = o->dijFound = -1; return; }

    int start = IDX(*sr, *sc), goal = IDX(*gr, *gc);
    bucketAstar(*sr, *sc, *gr, *gc, res);                                  /* ← poa_final.c 그대로 */
    DijRes dj = dijkstra(start, goal);
    o->found = res->found; o->dijFound = dj.found; o->dijExpanded = dj.expanded; o->dijCost = dj.cost;
    o->cost = res->cost; o->steps = res->found ? res->pathLen - 1 : 0; o->expanded = res->expanded; o->finalK = res->finalK;
    o->wmax = Q.wmax; o->poolUsed = Q.used; o->nbUsed = Q.nb; o->nbCap = (int)ceil(K_CAP * (Q.wmax + 1.0)) + 2;
    o->consistentBad = (int)checkConsistent();

    if (res->found) {                                                      /* 경로 검사 */
        int ok = 1, k;
        double sum = 0, risk = 0; o->minClear = 1000000;
        if (res->path[0] != start || res->path[res->pathLen - 1] != goal) ok = 0;
        for (k = 0; k < res->pathLen; k++) {
            int i = res->path[k];
            if (i < 0 || i >= N_CELLS || !passable[i]) { ok = 0; continue; }
            if (vstamp[i] == (int)(seed + 1)) ok = 0;                      /* 같은 칸을 두 번 지남 */
            vstamp[i] = (int)(seed + 1);
            if (distObs[i] < o->minClear) o->minClear = distObs[i];
            if (distObs[i] <= R_ROBOT) o->collCells++;
            if (distObs[i] < D_SAFE) o->nearCells++;
            if (k > 0) {
                int p = res->path[k - 1], d1 = abs(p / MAP_COLS - i / MAP_COLS) + abs(p % MAP_COLS - i % MAP_COLS);
                if (d1 != 1) ok = 0;                                       /* 4방향 한 칸 이동이어야 함 */
                sum += cellCost[i]; risk += RISK[terrain[i]];
            }
        }
        o->pathOk = ok; o->recostErr = fabs(sum - res->cost); o->riskSum = risk;
    }
}

static const char *HEADER = "seed,size,alpha,beta,k_cap,wall_cells,pair_ok,dist_ok,cost_ok,found,dij_found,cost,dij_cost,steps,path_ok,recost_err,min_clear,coll_cells,near_cells,risk_sum,expanded,dij_expanded,final_k,consistent_bad,pool_used,pool_cap,nb_used,nb_cap,wmax";

int main(int argc, char **argv) {
    int sr = 0, sc = 0, gr = 0, gc = 0;
    Row o; BucketResult res;
    hp = xalloc((size_t)4 * N_CELLS + 8, sizeof *hp); dD = xalloc(N_CELLS, sizeof *dD); doneF = xalloc(N_CELLS, 1);
    dRef = xalloc(N_CELLS, sizeof *dRef); vstamp = xalloc(N_CELLS, sizeof *vstamp);

    if (argc >= 5 && !strcmp(argv[1], "run")) {
        FILE *fp = fopen(argv[2], "w");
        unsigned s0 = (unsigned)atoi(argv[3]), s1 = (unsigned)atoi(argv[4]);
        if (!fp) { fprintf(stderr, "열 수 없음: %s\n", argv[2]); return 1; }
        fprintf(fp, "%s\n", HEADER);
        for (unsigned s = s0; s < s1; s++) {
            runOne(s, &o, &res, &sr, &sc, &gr, &gc);
            fprintf(fp, "%u,%d,%g,%g,%g,%d,%d,%d,%d,%d,%d,%.15g,%.15g,%d,%d,%.3e,%d,%d,%d,%.6g,%d,%d,%g,%d,%d,%d,%d,%d,%.6g\n",
                    s, MAP_ROWS, ALPHA, BETA, K_CAP, o.wallCells, o.pair, o.distOk, o.costOk, o.found, o.dijFound, o.cost, o.dijCost, o.steps, o.pathOk,
                    o.recostErr, o.minClear, o.collCells, o.nearCells, o.riskSum, o.expanded, o.dijExpanded, o.finalK, o.consistentBad,
                    o.poolUsed, 4 * N_CELLS + 1, o.nbUsed, o.nbCap, o.wmax);
            free(res.path);
        }
        fclose(fp);
        return 0;
    }
    if (argc >= 4 && !strcmp(argv[1], "dump")) {
        FILE *fp = fopen(argv[3], "w");
        runOne((unsigned)atoi(argv[2]), &o, &res, &sr, &sc, &gr, &gc);
        if (!fp || !o.pair) { fprintf(stderr, "dump 실패\n"); return 1; }
        fprintf(fp, "%d %d %d %d %d %d %d %.15g %.15g %d %d %g %d\n", MAP_ROWS, MAP_COLS, sr, sc, gr, gc, res.found, res.cost, o.dijCost, res.expanded, o.dijExpanded, res.finalK, res.pathLen);
        for (int r = 0; r < MAP_ROWS; r++) { for (int c = 0; c < MAP_COLS; c++) fprintf(fp, "%d ", terrain[IDX(r, c)]); fprintf(fp, "\n"); }
        for (int k = 0; k < res.pathLen; k++) fprintf(fp, "%d %d\n", res.path[k] / MAP_COLS, res.path[k] % MAP_COLS);
        fclose(fp); free(res.path);
        return 0;
    }
    fprintf(stderr, "사용법: verify run <out.csv> <seed 시작> <seed 끝>  |  verify dump <seed> <out.txt>\n");
    return 1;
}
