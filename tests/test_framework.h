/*
 * test_framework.h
 *
 * Minimal unit-test framework for the l-equipe test suite (no external deps).
 */

#ifndef TEST_FRAMEWORK_H_
#define TEST_FRAMEWORK_H_

#include <cstdio>
#include <cmath>
#include <string>

static int g_checks = 0;
static int g_failures = 0;
static std::string g_current;

#define TEST_CASE(name) do { g_current = name; printf("[TEST] %s\n", name); } while (0)

#define CHECK(cond) do { \
	g_checks++; \
	if (!(cond)) { \
		g_failures++; \
		printf("  FAIL %s:%d: CHECK(%s)  [in %s]\n", __FILE__, __LINE__, #cond, g_current.c_str()); \
	} \
} while (0)

#define CHECK_CLOSE(a, b, tol) do { \
	g_checks++; \
	double _a = (double)(a); \
	double _b = (double)(b); \
	double _d = fabs(_a - _b); \
	double _s = (fabs(_b) > 1.0) ? fabs(_b) : 1.0; \
	if (!(_d <= (tol)*_s)) { \
		g_failures++; \
		printf("  FAIL %s:%d: CHECK_CLOSE(%s, %s): |%.17g - %.17g| = %.3e > %.1e  [in %s]\n", \
				__FILE__, __LINE__, #a, #b, _a, _b, _d, (tol)*_s, g_current.c_str()); \
	} \
} while (0)

#define TEST_SUMMARY() do { \
	printf("----------------------------------------\n"); \
	printf("checks: %d, failures: %d -> %s\n", g_checks, g_failures, g_failures ? "FAILED" : "OK"); \
	return g_failures ? 1 : 0; \
} while (0)

#endif /* TEST_FRAMEWORK_H_ */
