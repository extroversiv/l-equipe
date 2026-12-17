# Unit tests + golden regression runner for the l-equipe computation core.
# Only GSL is required (netcdf is needed solely by LEinputoutput/LEquipe main,
# which are not part of the computation core under test).

CXX ?= g++
CXXFLAGS ?= -O2 -Wall -MMD -MP
CPPFLAGS = -I/usr/local/include -I../code
LDLIBS = -L/usr/local/lib -lgsl -lgslcblas

CODE = ../code
BUILD = build

CORE_SRCS = LEanalysis.cpp LEons.cpp LEnetwork.cpp LEneuron.cpp LEphaseneuron.cpp \
            LErapidtheta.cpp LElif.cpp LEtype1type2.cpp LEclif.cpp LEtwoDlinear.cpp
OBJS = $(patsubst %.cpp,$(BUILD)/%.o,$(CORE_SRCS))

all: $(BUILD)/run_tests $(BUILD)/golden_run

$(BUILD):
	mkdir -p $(BUILD)

$(BUILD)/%.o: $(CODE)/%.cpp | $(BUILD)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -c -o $@ $<

$(BUILD)/run_tests: test_main.cpp $(OBJS) test_framework.h helpers.h | $(BUILD)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ test_main.cpp $(OBJS) $(LDLIBS)

$(BUILD)/golden_run: golden_run.cpp $(OBJS) helpers.h | $(BUILD)
	$(CXX) $(CXXFLAGS) $(CPPFLAGS) -o $@ golden_run.cpp $(OBJS) $(LDLIBS)

-include $(BUILD)/*.d

# run unit tests only
test: all
	./$(BUILD)/run_tests

# run unit tests and bitwise-diff the golden scenario output against golden/expected.txt
check: all
	./$(BUILD)/run_tests
	./$(BUILD)/golden_run > $(BUILD)/golden_current.txt
	diff -u golden/expected.txt $(BUILD)/golden_current.txt
	@echo "GOLDEN MATCH"

# performance measurement (not part of correctness checks)
bench: all
	./$(BUILD)/golden_run bench

clean:
	rm -rf $(BUILD)

.PHONY: all test check bench clean
