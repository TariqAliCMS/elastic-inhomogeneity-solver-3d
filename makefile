CC      = gcc
CFLAGS  = -O2 -Wall -Isrc -fopenmp
LDFLAGS = -fopenmp -lfftw3_omp -lfftw3 -lm

SRC = src/main.c src/globals.c src/read_input.c src/init_microstructure.c \
      src/init_displacement.c src/elastic_solver.c
OBJ = $(SRC:.c=.o)
BIN = elastic_solver
CONFIG  = config/input_params.txt
RESULTS = Sigma.txt init.txt disp.txt output_params.txt ana_stress.txt S11.png S22.png

CASES = ni_matrix_al_precipitate al_matrix_ni_precipitate
EXAMPLE_OUTPUTS = $(foreach c,$(CASES), \
	results/ni_al/$(c)/Sigma.txt results/ni_al/$(c)/ana_stress.txt \
	results/ni_al/$(c)/output_params.txt results/ni_al/$(c)/S11.png \
	results/ni_al/$(c)/S22.png) \
	results/ni_al/stress_components.png \
	results/ni_al/stress_profiles.png

all: $(BIN)

$(BIN): $(OBJ)
	$(CC) $(CFLAGS) $(OBJ) -o $(BIN) $(LDFLAGS)

src/%.o: src/%.c src/globals.h
	$(CC) $(CFLAGS) -c $< -o $@

# Runs the solver on $(CONFIG), then automatically computes the matching
# isotropic Eshelby analytical solution (from the same elastic constants -
# scripts/analytical_eshelby.py) and plots both: writes ana_stress.txt,
# S11.png, S22.png alongside Sigma.txt.
run: $(BIN)
	./$(BIN)
	python3 scripts/analytical_eshelby.py $(CONFIG) ana_stress.txt
	python3 scripts/plot_stress.py Sigma.txt ana_stress.txt \
		$$(awk '/^dy /{print $$2}' $(CONFIG)) "" "solver run"

# Regenerates the results/ni_al/ example: runs the solver and the matching
# analytical.c for each case, then re-plots both individually and overlaid.
# Source/config (analytical.c, input_params.txt) are left alone - only
# EXAMPLE_OUTPUTS above is regenerated.
examples: $(BIN)
	@for c in $(CASES); do \
		echo "== $$c =="; \
		./$(BIN) results/ni_al/$$c/input_params.txt results/ni_al/$$c/output_params.txt; \
		cp Sigma.txt results/ni_al/$$c/Sigma.txt; \
		( cd results/ni_al/$$c && gcc analytical.c -lm -o analytical && ./analytical && rm -f analytical ); \
	done
	python3 scripts/plot_stress.py results/ni_al/ni_matrix_al_precipitate/Sigma.txt \
		results/ni_al/ni_matrix_al_precipitate/ana_stress.txt 1.0e-6 \
		results/ni_al/ni_matrix_al_precipitate/ "Ni matrix, Al precipitate"
	python3 scripts/plot_stress.py results/ni_al/al_matrix_ni_precipitate/Sigma.txt \
		results/ni_al/al_matrix_ni_precipitate/ana_stress.txt 1.0e-6 \
		results/ni_al/al_matrix_ni_precipitate/ "Al matrix, Ni precipitate"
	python3 scripts/plot_stress_compare.py \
		results/ni_al/ni_matrix_al_precipitate "Ni matrix, Al precipitate" \
		results/ni_al/al_matrix_ni_precipitate "Al matrix, Ni precipitate" \
		1.0e-6 results/ni_al/stress_components.png
	python3 scripts/plot_main_figure.py results/ni_al results/ni_al/stress_profiles.png

# 2D mid-plane maps and 3D cut-away views (needs pyvista). Runs both cases again
# to write the full stress field (stress_field.bin, not tracked in git).
fields: $(BIN)
	@for c in $(CASES); do \
		./$(BIN) results/ni_al/$$c/input_params.txt results/ni_al/$$c/output_params.txt; \
		mv stress_field.bin results/ni_al/$$c/; \
	done
	python3 scripts/plot_fields_2d.py results/ni_al/ni_matrix_al_precipitate \
		results/ni_al/al_matrix_ni_precipitate results/ni_al/stress_fields_2d.png
	python3 scripts/plot_field_3d.py results/ni_al/ni_matrix_al_precipitate results/ni_al/stress_3d_xx.png xx
	python3 scripts/plot_field_3d.py results/ni_al/ni_matrix_al_precipitate results/ni_al/stress_3d_vm.png vm

# Removes the build and the outputs of `make run`. The archived example
# results under results/ are tracked in git and are NOT touched; use
# `make clean-examples` to delete those too (then `make examples` rebuilds them).
clean:
	rm -f $(OBJ) $(BIN) $(RESULTS) disp.txt init.txt

clean-examples:
	rm -f $(EXAMPLE_OUTPUTS)

.PHONY: all run examples fields clean clean-examples
