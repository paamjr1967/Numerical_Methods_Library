#ifndef _ALLH
#define _ALLH
typedef unsigned long size_t; typedef long ptrdiff_t; typedef struct _FILE FILE; typedef int va_list;
typedef long time_t;
#define NULL ((void*)0)
#define EOF (-1)
#define va_start(a,b) __va_start(a)
#define va_end(a) __va_end(a)
extern FILE *stdout, *stderr, *stdin; extern int errno;
void *malloc(size_t n); void *calloc(size_t n, size_t s); void *realloc(void *p, size_t n); void free(void *p);
void abort(void); void exit(int); int abs(int); long labs(long); int atexit(void(*f)(void)); char *getenv(const char*); int atoi(const char*); double atof(const char*); int rand(void); void srand(unsigned int);
double strtod(const char*, char**); long strtol(const char*,char**,int); unsigned long strtoul(const char*,char**,int); void qsort(void*,size_t,size_t,int(*c)(const void*,const void*));
int printf(const char*,...); int fprintf(FILE*,const char*,...); int sprintf(char*,const char*,...); int snprintf(char*,size_t,const char*,...); int vprintf(const char*,va_list); int vfprintf(FILE*,const char*,va_list); int scanf(const char*,...); int fscanf(FILE*,const char*,...); int sscanf(const char*,const char*,...);
FILE *fopen(const char*,const char*); int fclose(FILE*); int fflush(FILE*); size_t fread(void*,size_t,size_t,FILE*); size_t fwrite(const void*,size_t,size_t,FILE*); int fgetc(FILE*); int getc(FILE*); int fputc(int,FILE*); int putc(int,FILE*); int putchar(int); int puts(const char*); int fputs(const char*,FILE*); char *fgets(char*,int,FILE*); int ungetc(int,FILE*); int feof(FILE*); int unlink(const char*); FILE *tmpfile(void); FILE* fdopen(int,const char*); int mkstemp(char*); void perror(const char*); void rewind(FILE*);
void *memcpy(void*,const void*,size_t); void *memmove(void*,const void*,size_t); void *memset(void*,int,size_t); int memcmp(const void*,const void*,size_t); size_t strlen(const char*); int strcmp(const char*,const char*); int strncmp(const char*,const char*,size_t); char *strcpy(char*,const char*); char *strncpy(char*,const char*,size_t); char *strcat(char*,const char*); char *strchr(const char*,int); char *strerror(int);
int isspace(int); int isdigit(int); int toupper(int); int tolower(int);
double sin(double); double cos(double); double tan(double); double asin(double); double acos(double); double atan(double); double atan2(double,double); double sinh(double); double cosh(double); double tanh(double); double asinh(double); double acosh(double); double atanh(double); double exp(double); double exp2(double); double expm1(double); double log(double); double log10(double); double log2(double); double log1p(double); double pow(double,double); double sqrt(double); double fabs(double); double floor(double); double ceil(double); double fmod(double,double); double frexp(double,int*); double ldexp(double,int); double modf(double,double*); double hypot(double,double); double copysign(double,double); double fma(double,double,double); double erf(double); double erfc(double); double tgamma(double); double lgamma(double); double rint(double); double cbrt(double); double trunc(double); double nextafter(double,double); double fmax(double,double); double fmin(double,double); double lgamma_r(double,int*);
int isnan(double); int isinf(double); int isfinite(double); int finite(double); int signbit(double);
long double fabsl(long double); long double sqrtl(long double); long double floorl(long double); long double expl(long double); long double logl(long double);long double frexpl(long double,int*); long double ldexpl(long double,int); float fabsf(float); long double powl(long double,long double);
time_t time(time_t*); 
#define HUGE_VAL __builtin_inf_()
#define INFINITY __builtin_inf_()
#define NAN __builtin_nan_()
double __builtin_inf_(void); double __builtin_nan_(void); void __va_start(va_list); void __va_end(va_list);
#define assert(x) ((void)0)
#define DBL_MAX 1.7976931348623157e308
#define DBL_MIN 2.2250738585072014e-308
#define DBL_EPSILON 2.2204460492503131e-16
#define DBL_MANT_DIG 53
#define DBL_MAX_EXP 1024
#define DBL_MIN_EXP (-1021)
#define DBL_MAX_10_EXP 308
#define DBL_MIN_10_EXP (-307)
#define DBL_DIG 15
#define FLT_RADIX 2
#define FLT_EPSILON 1.1920929e-7f
#define FLT_MAX 3.40282347e38f
#define FLT_MIN 1.17549435e-38f
#define FLT_MANT_DIG 24
#define LDBL_EPSILON DBL_EPSILON
#define LDBL_MANT_DIG 53
#define LDBL_MAX DBL_MAX
#define LDBL_MIN DBL_MIN
#define LDBL_MAX_EXP 1024
#define LDBL_MIN_EXP (-1021)
#define CHAR_BIT 8
#define INT_MAX 2147483647
#define INT_MIN (-2147483647-1)
#define UINT_MAX 4294967295U
#define LONG_MAX 9223372036854775807L
#define LONG_MIN (-9223372036854775807L-1L)
#define ULONG_MAX 18446744073709551615UL
#define SIZE_MAX 18446744073709551615UL
#define SHRT_MAX 32767
#define SHRT_MIN (-32768)
#define USHRT_MAX 65535
#define CHAR_MAX 127
#define CHAR_MIN (-128)
#define SCHAR_MAX 127
#define SCHAR_MIN (-128)
#define UCHAR_MAX 255
#define EXIT_SUCCESS 0
#define EXIT_FAILURE 1
#define RAND_MAX 2147483647
#endif
