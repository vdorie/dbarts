#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
void rc_getRuntimeVersion(int* a,int* b,int* c){*a=4;*b=6;*c=0;}
void ext_throwError(const char* f,...){fprintf(stderr,"throw %s\n",f);exit(3);}
