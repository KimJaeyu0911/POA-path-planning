/* =====================================================================================================
   R3 R값 세트 (크기·α·β 지정 버전)
   - 원본 risk_exp.c 의 runRset(크기 256 고정, α·β 하드코딩)과 같은 방식이고 크기와 (α, β)를 인자로 받는다.
   - risk_exp.c 를 그대로 include 해서 map 생성 / A* / CSV 기록 함수를 똑같이 쓴다 (원본은 수정하지 않음)
   - map seed = base_seed + 크기*1000 + map 번호 (원본 규칙)

   사용 : ./risk_rset_size N base_seed tag size alpha beta   → r3_rset_<tag>.csv
   ===================================================================================================== */
#define main risk_exp_main
#include "risk_exp.c"
#undef main

static void runRsetSize(int N, unsigned base, const char *tag, int sz, double alpha, double beta) {
    const char *SN[4] = { "S0_base", "S1_linear", "S2_convex", "S3_concave" };
    double SET[4][5] = {
        { 0.0, 0.2,  0.5, 0.8, 1.0 },   // 기본
        { 0.0, 0.25, 0.5, 0.75, 1.0 },  // 등간격
        { 0.0, 0.05, 0.2, 0.5, 1.0 },   // 위험한 쪽에 값이 몰림
        { 0.0, 0.4,  0.7, 0.9, 1.0 },   // 덜 위험한 쪽도 큼
    };
    double BASE_R[5] = { 0.0, 0.2, 0.5, 0.8, 1.0 };
    char fn[64]; snprintf(fn, sizeof fn, "r3_rset_%s.csv", tag);
    FILE *fp = fopen(fn, "w"); fputs(HDR, fp);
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
            Config cfg = { SN[k], alpha, beta, 1 };
            memcpy(RISK, SET[k], sizeof SET[k]);
            prepareCost(&cfg); astar(sr, sc, gr, gc, &results[0]);
            memcpy(RISK, BASE_R, sizeof BASE_R);          // 평가는 기본 R로 (risk_sum 비교 기준 통일)
            writeRow(fp, "R3", sz, m, seed, SN[k], alpha, beta, 1, &results[0], -1, 0);
        }
        fflush(fp);
    }
    fclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 7) { printf("usage: %s N base_seed tag size alpha beta\n", argv[0]); return 1; }
    int N = atoi(argv[1]); unsigned base = (unsigned)strtoul(argv[2], 0, 10); int sz = atoi(argv[4]);
    double alpha = atof(argv[5]), beta = atof(argv[6]);
    if (sz < 16 || sz > MAXR) { printf("size must be 16..%d\n", MAXR); return 1; }
    shufState = base ^ 0x9e3779b9u;
    printf("mode=rset-size N=%d base_seed=%u tag=%s size=%d alpha=%g beta=%g\n", N, base, argv[3], sz, alpha, beta);
    runRsetSize(N, base, argv[3], sz, alpha, beta);
    return 0;
}
