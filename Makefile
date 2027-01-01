ifeq ($(origin FC),default)
FC = gfortran
endif
FFLAGS  ?= -O2 -Wall -Wextra -std=f2008 -fcheck=bounds
BUILD   := build
PROGS   := bisection exponential ode

all: $(addprefix $(BUILD)/,$(PROGS))

$(BUILD)/%: src/%.f90 | $(BUILD)
	$(FC) $(FFLAGS) -J $(BUILD) $< -o $@

$(BUILD) results figures:
	mkdir -p $@

# run the three programs (they also check their own results)
run test: all | results
	./$(BUILD)/bisection
	./$(BUILD)/exponential
	./$(BUILD)/ode

# figures from results/*.dat (needs Python with numpy and matplotlib)
plot: run | figures
	python3 plot_results.py

clean:
	rm -rf $(BUILD)

.PHONY: all run test plot clean
