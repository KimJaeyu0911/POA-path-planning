/* =====================================================================================================
   [2차 연구과제] 경로 위험도 파트 재실험
   base_risk.c = astar_cost.c 사본 (MAXR 1024, RISK 변경 가능, H 끄기 스위치, 시간 측정은 초기화 이후부터)

   모드
     ./risk_exp abl  N base_seed   : 실험 R1. ablation 4설정 x 크기 128/256/512/1024, Dijkstra(H=0) 비용 대조
     ./risk_exp sens N base_seed tag : 실험 R2. 크기 256, alpha {0,1,3,5,10} x beta {0,1,2,4}
     ./risk_exp rset N base_seed   : 실험 R3. 크기 256, 순서를 유지한 R값 세트 4종 (alpha=3, beta=2)

   - map마다 seed = base_seed + size*1000 + map번호 로 srand → CSV에 seed를 남겨 같은 map을 다시 만들 수 있음
   - 같은 map에서 모든 설정 실행, 실행 순서는 map마다 무작위(별도 난수 사용, map 생성 난수에 영향 없음)
   ===================================================================================================== */
#include "base_risk.c"

static unsigned int shufState = 12345u;
static int shufInt(int n) { shufState = shufState * 1103515245u + 12345u; return (int)((shufState >> 8) % (unsigned)n); }
static void shuffle(int *a, int n) { for (int i = n - 1; i > 0; i--) { int k = shufInt(i + 1), t = a[i]; a[i] = a[k]; a[k] = t; } }

/* 추가 지표 : 지형별 통과 칸 수, 장애물 근접 칸 수(d < D_SAFE) */
typedef struct { int tcnt[5]; int nearCnt; } Extra;
static Extra extraMetrics(const Result *res) {
    Extra e; memset(&e, 0, sizeof(e));
    for (int k = 1; k < res->pathLen; k++) {           // start 제외 (riskSum과 같은 기준)
        int r = res->pathR[k], c = res->pathC[k];
        e.tcnt[terrain[r][c]]++;
        if (distObs[r][c] < D_SAFE) e.nearCnt++;
    }
    return e;
}

static Result dres;   // Dijkstra 대조용

static void writeRow(FILE *fp, const char *tag, int sz, int m, unsigned seed, const char *cfgName,
                     double a, double b, int inflate, const Result *res, double dijCost, int dijExp) {
    if (!res->found) {
        fprintf(fp, "%s,%d,%d,%u,%s,%.3f,%.3f,%d,0,,,,,,,,,,,,,,%d,%.5f,,\n", tag, sz, m, seed, cfgName, a, b, inflate,
                res->expanded, res->timeMs);
        return;
    }
    Metrics mt = evaluatePath(res, EVAL_ALPHA, EVAL_BETA);
    Extra ex = extraMetrics(res);
    fprintf(fp, "%s,%d,%d,%u,%s,%.3f,%.3f,%d,1,%d,%.6f,%.4f,%d,%d,%.4f,%d,%d,%d,%d,%d,%d,%d,%.5f,",
            tag, sz, m, seed, cfgName, a, b, inflate, mt.steps, res->cost, mt.riskSum, mt.minClear, mt.unsafe,
            mt.fullCost, ex.tcnt[0], ex.tcnt[1], ex.tcnt[2], ex.tcnt[3], ex.tcnt[4], ex.nearCnt,
            res->expanded, res->timeMs);
    if (dijCost >= 0) fprintf(fp, "%.6f,%d\n", dijCost, dijExp); else fprintf(fp, ",\n");
}

static const char *HDR = "tag,size,map,seed,config,alpha,beta,inflate,found,steps,cost,risk_sum,min_clear,unsafe,"
                         "full_cost,n_flat,n_grass,n_gravel,n_reed,n_mud,near_cnt,expanded,time_ms,dij_cost,dij_expanded\n";

/* ---------------- R1 : ablation ---------------- */
static void runAbl(int N, unsigned base) {
    int sizes[4] = { 128, 256, 512, 1024 };
    FILE *fp = fopen("r1_ablation.csv", "w"); fputs(HDR, fp);
    long cmp = 0, mismatch = 0; double maxDiff = 0;
    for (int s = 0; s < 4; s++) {
        int sz = sizes[s];
        for (int m = 0; m < N; m++) {
            unsigned seed = base + (unsigned)sz * 1000u + (unsigned)m;
            srand(seed);
            generateMap(sz, sz, 0.15);
            computeObstacleDistance();
            int sr, sc, gr, gc;
            if (!pickStartGoal(&sr, &sc, &gr, &gc)) { fprintf(stderr, "start/goal fail size %d map %d\n", sz, m); continue; }
            int order[NCFG]; for (int k = 0; k < NCFG; k++) order[k] = k; shuffle(order, NCFG);
            for (int q = 0; q < NCFG; q++) {
                int k = order[q];
                prepareCost(&CONFIGS[k]);
                USE_H = 1; astar(sr, sc, gr, gc, &results[k]);
                USE_H = 0; astar(sr, sc, gr, gc, &dres); USE_H = 1;
                double dc = dres.found ? dres.cost : -1;
                if (results[k].found != dres.found) mismatch++;
                else if (results[k].found) {
                    cmp++; double df = fabs(results[k].cost - dres.cost);
                    if (df > maxDiff) maxDiff = df;
                    if (df > 1e-6) mismatch++;
                }
                writeRow(fp, "R1", sz, m, seed, CONFIGS[k].name, CONFIGS[k].alpha, CONFIGS[k].beta, CONFIGS[k].inflate,
                         &results[k], dres.found ? dc : -1, dres.expanded);
            }
        }
        fprintf(stderr, "R1 size %d done\n", sz);
    }
    fclose(fp);
    printf("Dijkstra check: compared %ld found pairs, mismatch %ld, max diff %.3g\n", cmp, mismatch, maxDiff);
}

/* ---------------- R2 : alpha, beta 민감도 ---------------- */
static void runSens(int N, unsigned base, const char *tag) {
    double AL[5] = { 0, 1, 2.5, 5, 10 }, BE[4] = { 0, 1, 2, 4 };
    char fn[64]; snprintf(fn, sizeof fn, "r2_sens_%s.csv", tag);
    FILE *fp = fopen(fn, "w"); fputs(HDR, fp);
    int sz = 256;
    for (int m = 0; m < N; m++) {
        unsigned seed = base + (unsigned)sz * 1000u + (unsigned)m;
        srand(seed);
        generateMap(sz, sz, 0.15);
        computeObstacleDistance();
        int sr, sc, gr, gc;
        if (!pickStartGoal(&sr, &sc, &gr, &gc)) continue;
        int order[20]; for (int k = 0; k < 20; k++) order[k] = k; shuffle(order, 20);
        for (int q = 0; q < 20; q++) {
            int k = order[q];
            Config cfg = { "AB", AL[k / 4], BE[k % 4], 1 };
            char name[32]; snprintf(name, sizeof name, "a%g_b%g", cfg.alpha, cfg.beta);
            prepareCost(&cfg);
            astar(sr, sc, gr, gc, &results[0]);
            writeRow(fp, tag, sz, m, seed, name, cfg.alpha, cfg.beta, 1, &results[0], -1, 0);
        }
    }
    fclose(fp);
}

/* ---------------- R3 : R값 세트 ---------------- */
static void runRset(int N, unsigned base) {
    const char *SN[4] = { "S0_base", "S1_linear", "S2_convex", "S3_concave" };
    double SET[4][5] = {
        { 0.0, 0.2,  0.5, 0.8, 1.0 },   // 기본
        { 0.0, 0.25, 0.5, 0.75, 1.0 },  // 등간격
        { 0.0, 0.05, 0.2, 0.5, 1.0 },   // 위험한 쪽에 값이 몰림
        { 0.0, 0.4,  0.7, 0.9, 1.0 },   // 덜 위험한 쪽도 큼
    };
    double BASE_R[5] = { 0.0, 0.2, 0.5, 0.8, 1.0 };
    FILE *fp = fopen("r3_rset.csv", "w"); fputs(HDR, fp);
    int sz = 256;
    for (int m = 0; m < N; m++) {
        unsigned seed = base + (unsigned)sz * 1000u + (unsigned)m;
        srand(seed);
        generateMap(sz, sz, 0.15);
        computeObstacleDistance();
        int sr, sc, gr, gc;
        if (!pickStartGoal(&sr, &sc, &gr, &gc)) continue;
        /* 기준 : Inflate (위험도 미반영) */
        Config inf = { "Inflate", 0, 0, 1 };
        memcpy(RISK, BASE_R, sizeof BASE_R);
        prepareCost(&inf); astar(sr, sc, gr, gc, &results[0]);
        writeRow(fp, "R3", sz, m, seed, "Inflate", 0, 0, 1, &results[0], -1, 0);
        int order[4] = { 0, 1, 2, 3 }; shuffle(order, 4);
        for (int q = 0; q < 4; q++) {
            int k = order[q];
            Config cfg = { SN[k], 2.5, 2.0, 1 };
            memcpy(RISK, SET[k], sizeof SET[k]);
            prepareCost(&cfg); astar(sr, sc, gr, gc, &results[0]);
            memcpy(RISK, BASE_R, sizeof BASE_R);          // 평가는 기본 R로 (risk_sum 비교 기준 통일)
            writeRow(fp, "R3", sz, m, seed, SN[k], 2.5, 2.0, 1, &results[0], -1, 0);
        }
    }
    fclose(fp);
}

/* ---------------- dump : 사례 그림용 (map, 4설정 경로를 텍스트로 저장) ---------------- */
static const char *REDUMP_IN = NULL;   /* (사본에만 추가) 값이 있으면 이 dump 파일의 map을 그대로 쓴다 */
static void runDump(int sz, unsigned seed, const char *fn) {
    int sr, sc, gr, gc;
    if (REDUMP_IN) {
        FILE *fin = fopen(REDUMP_IN, "r");
        if (!fin || fscanf(fin, "%d %d %d %d %d", &sz, &sr, &sc, &gr, &gc) != 5) { printf("fail\n"); return; }
        ROWS = COLS = sz;
        for (int i = 0; i < sz; i++) for (int j = 0; j < sz; j++) if (fscanf(fin, "%d", &terrain[i][j]) != 1) { printf("fail\n"); return; }
        fclose(fin); computeObstacleDistance();
    } else {
        srand(seed);
        generateMap(sz, sz, 0.15);
        computeObstacleDistance();
        if (!pickStartGoal(&sr, &sc, &gr, &gc)) { printf("fail\n"); return; }
    }
    FILE *fp = fopen(fn, "w");
    fprintf(fp, "%d %d %d %d %d\n", sz, sr, sc, gr, gc);
    for (int i = 0; i < sz; i++) { for (int j = 0; j < sz; j++) fprintf(fp, "%d ", terrain[i][j]); fprintf(fp, "\n"); }
    for (int k = 0; k < NCFG; k++) {
        prepareCost(&CONFIGS[k]); astar(sr, sc, gr, gc, &results[k]);
        Metrics mt = evaluatePath(&results[k], EVAL_ALPHA, EVAL_BETA);
        fprintf(fp, "%s %d %d %.2f %d %d", CONFIGS[k].name, results[k].found, mt.steps, mt.riskSum, mt.minClear, mt.unsafe);
        for (int q = 0; q < results[k].pathLen; q++) fprintf(fp, " %d,%d", results[k].pathR[q], results[k].pathC[q]);
        fprintf(fp, "\n");
    }
    fclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 4) { printf("usage: %s abl|sens|rset N base_seed [tag]\n", argv[0]); return 1; }
    int N = atoi(argv[2]); unsigned base = (unsigned)strtoul(argv[3], 0, 10);
    shufState = base ^ 0x9e3779b9u;
    printf("mode=%s N=%d base_seed=%u\n", argv[1], N, base);
    if (!strcmp(argv[1], "abl")) runAbl(N, base);
    else if (!strcmp(argv[1], "sens")) runSens(N, base, argc >= 5 ? argv[4] : "tune");
    else if (!strcmp(argv[1], "rset")) runRset(N, base);
    else if (!strcmp(argv[1], "dump")) runDump(N, base, argc >= 5 ? argv[4] : "dump.txt");
    else if (!strcmp(argv[1], "redump")) { REDUMP_IN = argv[4]; runDump(0, 0, argv[5]); }   /* (사본에만 추가) redump 0 0 입력파일 출력파일 */
    return 0;
}
