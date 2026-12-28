/* =====================================================================================================
   R2 세밀 격자 (크기 지정 버전) : alpha, beta 를 각각 0 ~ 10, 0.5 간격 (21 x 21 = 441 조합)
   - risk_fine.c 와 같은 방식이고 map 크기를 인자로 받는다 (risk_fine.c 는 256 고정).
   - risk_exp.c 를 그대로 include 해서 map 생성 / A* / CSV 기록 함수를 똑같이 쓴다 (원본은 수정하지 않음)
   - map seed = base_seed + 크기*1000 + map 번호 (원본 규칙)

   사용 : ./risk_size N base_seed tag size   → r2_fine_<tag>.csv
   ===================================================================================================== */
#define main risk_exp_main
#include "risk_exp.c"
#undef main

#define NSTEP 21                                  /* 0, 0.5, 1, ..., 10 */
#define NCOMBO (NSTEP * NSTEP)

static void runFineSize(int N, unsigned base, const char *tag, int sz) {
    char fn[64]; snprintf(fn, sizeof fn, "r2_fine_%s.csv", tag);
    FILE *fp = fopen(fn, "w"); fputs(HDR, fp);
    static int order[NCOMBO];
    for (int m = 0; m < N; m++) {
        unsigned seed = base + (unsigned)sz * 1000u + (unsigned)m;
        srand(seed);
        generateMap(sz, sz, 0.15);
        computeObstacleDistance();
        int sr, sc, gr, gc;
        if (!pickStartGoal(&sr, &sc, &gr, &gc)) continue;
        for (int k = 0; k < NCOMBO; k++) order[k] = k;
        shuffle(order, NCOMBO);
        for (int q = 0; q < NCOMBO; q++) {
            int k = order[q];
            Config cfg = { "AB", 0.5 * (k / NSTEP), 0.5 * (k % NSTEP), 1 };   /* alpha = 0.5*i, beta = 0.5*j */
            char name[32]; snprintf(name, sizeof name, "a%g_b%g", cfg.alpha, cfg.beta);
            prepareCost(&cfg);
            astar(sr, sc, gr, gc, &results[0]);
            writeRow(fp, tag, sz, m, seed, name, cfg.alpha, cfg.beta, 1, &results[0], -1, 0);
        }
        fflush(fp);                                /* map 하나가 끝날 때마다 저장 (중간에 멈춰도 결과가 남음) */
        if ((m + 1) % 10 == 0) fprintf(stderr, "%s: map %d / %d\n", tag, m + 1, N);
    }
    fclose(fp);
}

int main(int argc, char **argv) {
    if (argc < 5) { printf("usage: %s N base_seed tag size\n", argv[0]); return 1; }
    int N = atoi(argv[1]); unsigned base = (unsigned)strtoul(argv[2], 0, 10); int sz = atoi(argv[4]);
    if (sz < 16 || sz > MAXR) { printf("size must be 16..%d\n", MAXR); return 1; }
    shufState = base ^ 0x9e3779b9u;
    printf("mode=fine-size N=%d base_seed=%u tag=%s size=%d combos=%d\n", N, base, argv[3], sz, NCOMBO);
    runFineSize(N, base, argv[3], sz);
    return 0;
}
