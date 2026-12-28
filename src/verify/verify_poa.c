/* poa_final.c 를 수정 없이 include 해서 Dijkstra 등 독립 구현과 대조한다 (사용법은 verify_core.h 위쪽 주석).
   원래 검증 실행 파일의 include 줄에 있던 절대 경로를 상대 경로로 바꾼 것이다. */
#define main poa_final_main
#include "../poa_final.c"
#undef main
#include "verify_core.h"
